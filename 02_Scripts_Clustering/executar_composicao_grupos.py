"""
TCC II - Informática Biomédica (UFCSPA)
Script de Verificação da Composição dos Grupos e Métricas Complementares

Gera tabelas e relatório reproduzível detalhando:
1. Composição dos grupos do K-Medoids (Gower) e da LCA frente aos perfis latentes (seed=42)
2. Concentração de carcinomas do Perfil 3 no grupo intermediário do K-Medoids
3. Diagnósticos e taxas realizadas por perfil e na categoria Bethesda III (sem NIFTP)
4. Variância explicada (R²) de idade e diâmetro no K-Prototypes vs. K-Medoids
5. Critérios AIC e BIC da LCA para k = 2, 3 e 4
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score
from sklearn.preprocessing import StandardScaler, OrdinalEncoder
from sklearn_extra.cluster import KMedoids
from kmodes.kprototypes import KPrototypes
from stepmix.stepmix import StepMix
import gower

warnings.filterwarnings("ignore")

DIR_SCRIPTS = os.path.dirname(os.path.abspath(__file__))
DIR_PROJETO = os.path.dirname(DIR_SCRIPTS)
DIR_GERACAO = os.path.join(DIR_PROJETO, "01_Dados_e_Geracao")
DIR_SAIDA = os.path.join(DIR_PROJETO, "03_Resultados", "comparacao_4_algoritmos")
os.makedirs(DIR_SAIDA, exist_ok=True)

sys.path.insert(0, DIR_GERACAO)
from gerar_dados_sinteticos import gerar_base_nodulos_sinteticos  # noqa: E402

COLUNAS_FEATURES = [
    "idade",
    "sexo",
    "citologia",
    "usg_tamanho_nodulo_maior",
    "usg_conteudo_nodulo",
    "usg_ecogenicidade_nodulo",
    "usg_contorno_nodulo",
    "usg_formato",
    "usg_halo_nodulo",
    "usg_fluxo_nodulo",
    "usg_microcalcificacoes",
    "usg_linfonodos",
]
COLUNAS_CONTINUAS = ["idade", "usg_tamanho_nodulo_maior"]
COLUNAS_CATEGORICAS = [c for c in COLUNAS_FEATURES if c not in COLUNAS_CONTINUAS]
IS_CAT = [c in COLUNAS_CATEGORICAS for c in COLUNAS_FEATURES]


def _r2_particao(valores, rotulos):
    """Calcula a proporção da variância explicada (R²) de uma variável contínua por uma partição."""
    sst = float(np.sum((valores - np.mean(valores)) ** 2))
    sse = float(
        sum(np.sum((valores[rotulos == g] - np.mean(valores[rotulos == g])) ** 2) for g in np.unique(rotulos))
    )
    return 1.0 - sse / sst


def main():
    df, df_perfis = gerar_base_nodulos_sinteticos(500, random_state=42, retornar_perfis=True)
    df["perfil_latente"] = df_perfis["perfil_latente"]

    dist = np.nan_to_num(gower.gower_matrix(df[COLUNAS_FEATURES], cat_features=IS_CAT), nan=0.0)
    np.fill_diagonal(dist, 0.0)
    km_labels = KMedoids(
        n_clusters=3, metric="precomputed", method="pam", init="build", random_state=42
    ).fit_predict(dist)
    df["cluster_kmedoids"] = km_labels

    # K-Prototypes
    df_kp = df[COLUNAS_FEATURES].copy()
    for col in COLUNAS_CONTINUAS:
        df_kp[col] = StandardScaler().fit_transform(df_kp[[col]])
    cat_idx = [COLUNAS_FEATURES.index(c) for c in COLUNAS_CATEGORICAS]
    kp_labels = KPrototypes(n_clusters=3, init="Cao", n_init=10, random_state=42, verbose=0).fit_predict(
        df_kp.values, categorical=cat_idx
    )
    df["cluster_kprototypes"] = kp_labels

    # LCA
    x_lca = np.hstack(
        [
            StandardScaler().fit_transform(df[COLUNAS_CONTINUAS]),
            OrdinalEncoder().fit_transform(df[COLUNAS_CATEGORICAS]),
        ]
    )
    meas = {
        "continuas": {"model": "continuous", "n_columns": len(COLUNAS_CONTINUAS)},
        "categoricas": {"model": "categorical", "n_columns": len(COLUNAS_CATEGORICAS)},
    }
    lca_criterios = []
    lca_labels = None
    for k in (2, 3, 4):
        m = StepMix(
            n_components=k, measurement=meas, n_init=20, max_iter=1000, random_state=42, verbose=0
        )
        m.fit(x_lca)
        lca_criterios.append({"k": k, "AIC": float(m.aic(x_lca)), "BIC": float(m.bic(x_lca))})
        if k == 3:
            lca_labels = m.predict(x_lca)
    df["cluster_lca"] = lca_labels

    # Cruzamentos
    ct_km = pd.crosstab(df["cluster_kmedoids"], df["perfil_latente"])
    ct_km_ca = pd.crosstab(
        df[df["cancer_de_tireoide"] == 1]["cluster_kmedoids"],
        df[df["cancer_de_tireoide"] == 1]["perfil_latente"],
    )
    ct_lca = pd.crosstab(df["cluster_lca"], df["perfil_latente"])

    ct_km.to_csv(os.path.join(DIR_SAIDA, "composicao_kmedoids_vs_perfis.csv"), sep=";")
    ct_lca.to_csv(os.path.join(DIR_SAIDA, "composicao_lca_vs_perfis.csv"), sep=";")

    ari_kp = float(adjusted_rand_score(df["perfil_latente"], kp_labels))
    r2_kp_id = _r2_particao(df["idade"].values, kp_labels)
    r2_kp_diam = _r2_particao(df["usg_tamanho_nodulo_maior"].values, kp_labels)
    r2_km_id = _r2_particao(df["idade"].values, km_labels)
    r2_km_diam = _r2_particao(df["usg_tamanho_nodulo_maior"].values, km_labels)
    beth3_malig = float(df[df["citologia"] == 3]["cancer_de_tireoide"].mean())

    md_path = os.path.join(DIR_SAIDA, "composicao_perfis_e_metricas_extras.md")
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("# Composição dos Grupos e Métricas Complementares (Semente 42)\n\n")
        f.write("## 1. Perfis Geradores Realizados\n")
        for p in (1, 2, 3):
            sub = df[df["perfil_latente"] == p]
            f.write(
                f"- **Perfil {p}:** n = {len(sub)} | malignidade estrita = {sub['cancer_de_tireoide'].mean()*100:.1f}%\n"
            )
        f.write(f"- **Malignidade estrita em Bethesda III:** {beth3_malig*100:.1f}%\n\n")
        f.write("## 2. K-Medoids (k=3) x Perfis Latentes\n\n")
        f.write(ct_km.to_markdown() + "\n\n")
        f.write("### Carcinomas estritos por perfil dentro de cada cluster do K-Medoids\n\n")
        f.write(ct_km_ca.to_markdown() + "\n\n")
        f.write("## 3. LCA (k=3) x Perfis Latentes\n\n")
        f.write(ct_lca.to_markdown() + "\n\n")
        f.write("## 4. Variância Explicada (R²) por Variáveis Contínuas e ARI do K-Prototypes\n")
        f.write(f"- **K-Prototypes ARI vs. perfis:** `{ari_kp:.4f}`\n")
        f.write(f"- **K-Prototypes R² (idade / diâmetro):** `{r2_kp_id*100:.1f}%` / `{r2_kp_diam*100:.1f}%`\n")
        f.write(f"- **K-Medoids R² (idade / diâmetro):** `{r2_km_id*100:.1f}%` / `{r2_km_diam*100:.1f}%`\n\n")
        f.write("## 5. Critérios AIC e BIC da LCA (StepMix, seed=42)\n\n")
        f.write(pd.DataFrame(lca_criterios).to_markdown(index=False) + "\n")

    print("[OK] Composição salva em:", md_path)
    print(f"K-Prototypes ARI={ari_kp:.4f} | R2 idade={r2_kp_id*100:.1f}% diam={r2_kp_diam*100:.1f}%")
    print(f"K-Medoids R2 idade={r2_km_id*100:.1f}% diam={r2_km_diam*100:.1f}%")
    print(f"Bethesda III malig estrita={beth3_malig*100:.1f}%")


if __name__ == "__main__":
    main()
