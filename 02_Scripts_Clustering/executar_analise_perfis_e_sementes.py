"""
TCC II - Informática Biomédica (UFCSPA)
Análise Complementar de Recuperação dos Perfis Latentes e Sensibilidade a 30 Sementes

Objetivo:
  1. Salvar os perfis latentes geradores da semente 42 em arquivo separado
     (sem alterar nodulos_sinteticos_500.csv, preservando o isolamento de rótulos).
  2. Avaliar a recuperação dos perfis (ARI) na semente 42 para:
     - LCA (StepMix)
     - K-Medoids (PAM sobre matriz de Gower)
     - Linha de base clínica: escore ACR TI-RADS agrupado em 3 faixas (TR1-TR3, TR4, TR5)
  3. Replicar a avaliação em 30 sementes aleatórias independentes (0 a 29),
     verificando também a seleção de k pelo mínimo do BIC na LCA.
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score
from sklearn.preprocessing import StandardScaler, OrdinalEncoder
from sklearn_extra.cluster import KMedoids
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


def _avaliar_semente(df, perfis, n_init_lca=10, max_iter_lca=500):
    """Executa K-Medoids (Gower), LCA (StepMix) e baseline TI-RADS frente aos perfis latentes."""
    df_feat = df[COLUNAS_FEATURES].copy()

    # Matriz de Gower sobre os 12 atributos pré-operatórios independentes
    dist = gower.gower_matrix(df_feat, cat_features=IS_CAT)
    dist = np.nan_to_num(dist, nan=0.0)
    np.fill_diagonal(dist, 0.0)

    km_labels = KMedoids(
        n_clusters=3, metric="precomputed", method="pam", init="build", random_state=42
    ).fit_predict(dist)
    ari_km = float(adjusted_rand_score(perfis, km_labels))

    # Linha de base unidimensional pelo ACR TI-RADS agrupado em 3 faixas: {TR1-TR3, TR4, TR5}
    tirads_3_faixas = df["usg_acr_nodulo"].map({1: 1, 2: 1, 3: 1, 4: 2, 5: 3}).values
    ari_tirads = float(adjusted_rand_score(perfis, tirads_3_faixas))

    # LCA mista via StepMix
    x_cont = StandardScaler().fit_transform(df_feat[COLUNAS_CONTINUAS])
    x_cat = OrdinalEncoder().fit_transform(df_feat[COLUNAS_CATEGORICAS])
    x_lca = np.hstack([x_cont, x_cat])

    measurement = {
        "continuas": {"model": "continuous", "n_columns": len(COLUNAS_CONTINUAS)},
        "categoricas": {"model": "categorical", "n_columns": len(COLUNAS_CATEGORICAS)},
    }

    bics = {}
    preds = {}
    for k in (2, 3, 4):
        modelo = StepMix(
            n_components=k,
            measurement=measurement,
            n_init=n_init_lca,
            max_iter=max_iter_lca,
            random_state=42,
            verbose=0,
        )
        modelo.fit(x_lca)
        bics[k] = float(modelo.bic(x_lca))
        preds[k] = modelo.predict(x_lca)

    k_bic_min = min(bics, key=bics.get)
    ari_lca = float(adjusted_rand_score(perfis, preds[3]))

    return {
        "ari_lca_vs_perfil": ari_lca,
        "ari_kmedoids_vs_perfil": ari_km,
        "ari_tirads_vs_perfil": ari_tirads,
        "bic_k2": bics[2],
        "bic_k3": bics[3],
        "bic_k4": bics[4],
        "k_bic_min": k_bic_min,
    }


def main():
    print("=" * 80)
    print("ANÁLISE DE RECUPERAÇÃO DOS PERFIS LATENTES (SEMENTE 42 E 30 SEMENTES)")
    print("=" * 80)

    # 1. Semente 42 (mesmos parâmetros da base salva nodulos_sinteticos_500.csv)
    df_42, df_perfis_42 = gerar_base_nodulos_sinteticos(
        n_amostras=500, random_state=42, retornar_perfis=True
    )
    caminho_perfis = os.path.join(DIR_SAIDA, "perfis_latentes_semente_42.csv")
    df_perfis_42.to_csv(caminho_perfis, sep=";", index=False, encoding="utf-8")
    print(f"[OK] Perfis latentes da semente 42 salvos em arquivo separado: {caminho_perfis}")

    res_42 = _avaliar_semente(
        df_42, df_perfis_42["perfil_latente"].values, n_init_lca=20, max_iter_lca=1000
    )
    print("\n[Semente 42]")
    print(f"  -> ARI LCA vs Perfis:       {res_42['ari_lca_vs_perfil']:.4f}")
    print(f"  -> ARI K-Medoids vs Perfis: {res_42['ari_kmedoids_vs_perfil']:.4f}")
    print(f"  -> ARI TI-RADS vs Perfis:   {res_42['ari_tirads_vs_perfil']:.4f}")
    print(
        f"  -> BIC LCA: k=2 ({res_42['bic_k2']:.2f}) | k=3 ({res_42['bic_k3']:.2f}) | k=4 ({res_42['bic_k4']:.2f})"
    )

    # 2. Análise de sensibilidade em 30 sementes aleatórias independentes (0 a 29)
    print("\n[Sensibilidade: 30 sementes (0 a 29)] Executando...")
    registros = []
    for s in range(30):
        df_s, df_perfis_s = gerar_base_nodulos_sinteticos(
            n_amostras=500, random_state=s, retornar_perfis=True
        )
        res_s = _avaliar_semente(
            df_s, df_perfis_s["perfil_latente"].values, n_init_lca=10, max_iter_lca=500
        )
        res_s["semente"] = s
        registros.append(res_s)

    df_30 = pd.DataFrame(registros)[
        [
            "semente",
            "ari_lca_vs_perfil",
            "ari_kmedoids_vs_perfil",
            "ari_tirads_vs_perfil",
            "bic_k2",
            "bic_k3",
            "bic_k4",
            "k_bic_min",
        ]
    ]
    caminho_csv_30 = os.path.join(DIR_SAIDA, "sensibilidade_30_sementes.csv")
    df_30.to_csv(caminho_csv_30, sep=";", index=False, encoding="utf-8")

    n_bic3 = int((df_30["k_bic_min"] == 3).sum())
    lca_mean, lca_std = df_30["ari_lca_vs_perfil"].mean(), df_30["ari_lca_vs_perfil"].std(ddof=0)
    km_mean, km_std = df_30["ari_kmedoids_vs_perfil"].mean(), df_30["ari_kmedoids_vs_perfil"].std(ddof=0)
    tr_mean, tr_std = df_30["ari_tirads_vs_perfil"].mean(), df_30["ari_tirads_vs_perfil"].std(ddof=0)

    print(f"  -> LCA ARI médio (30 sementes):       {lca_mean:.4f} (dp = {lca_std:.4f})")
    print(f"  -> K-Medoids ARI médio (30 sementes): {km_mean:.4f} (dp = {km_std:.4f})")
    print(f"  -> TI-RADS ARI médio (30 sementes):   {tr_mean:.4f} (dp = {tr_std:.4f})")
    print(f"  -> BIC escolheu k=3 em:               {n_bic3}/30 sementes")
    print(f"[OK] Tabela das 30 sementes salva em: {caminho_csv_30}")

    caminho_md = os.path.join(DIR_SAIDA, "resumo_analise_perfis_e_sementes.md")
    with open(caminho_md, "w", encoding="utf-8") as f:
        f.write("# Análise de Recuperação dos Perfis Latentes e Sensibilidade (30 Sementes)\n\n")
        f.write("## 1. Resultados na Semente Principal (seed = 42)\n")
        f.write(f"- **ARI LCA (`StepMix`, $k=3$) vs. perfis:** `{res_42['ari_lca_vs_perfil']:.4f}`\n")
        f.write(f"- **ARI ACR TI-RADS agrupado (`TR1-TR3`, `TR4`, `TR5`) vs. perfis:** `{res_42['ari_tirads_vs_perfil']:.4f}`\n")
        f.write(f"- **ARI K-Medoids (`PAM` + Gower, $k=3$) vs. perfis:** `{res_42['ari_kmedoids_vs_perfil']:.4f}`\n")
        f.write(f"- **BIC da LCA:** $k=2$: `{res_42['bic_k2']:.2f}` | $k=3$: `{res_42['bic_k3']:.2f}` | $k=4$: `{res_42['bic_k4']:.2f}`\n\n")
        f.write("## 2. Análise de Sensibilidade (30 sementes independentes: 0 a 29)\n")
        f.write(f"- **ARI médio LCA:** `{lca_mean:.4f}` (desvio-padrão = `{lca_std:.4f}`)\n")
        f.write(f"- **ARI médio K-Medoids:** `{km_mean:.4f}` (desvio-padrão = `{km_std:.4f}`)\n")
        f.write(f"- **ARI médio ACR TI-RADS:** `{tr_mean:.4f}` (desvio-padrão = `{tr_std:.4f}`)\n")
        f.write(f"- **Seleção pelo mínimo do BIC:** $k=3$ selecionado em **{n_bic3}/30** sementes\n")
    print(f"[OK] Resumo salvo em: {caminho_md}")


if __name__ == "__main__":
    main()
