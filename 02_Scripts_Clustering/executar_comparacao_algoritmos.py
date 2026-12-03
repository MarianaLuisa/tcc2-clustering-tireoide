"""
TCC II - Informática Biomédica (UFCSPA)
Script de Comparação Metodológica de 4 Algoritmos de Agrupamento
1. K-Medoids (PAM com Métrica de Dissimilaridade de Gower)
2. Agrupamento Hierárquico Aglomerativo (Average Linkage com Gower)
3. K-Prototypes (kmodes - Otimização Direta em Dados Mistos)
4. Análise de Classes Latentes (LCA / StepMix - Modelagem Probabilística)
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.metrics import silhouette_score, adjusted_rand_score
from sklearn.preprocessing import StandardScaler, OrdinalEncoder
from sklearn.cluster import AgglomerativeClustering
from sklearn_extra.cluster import KMedoids
from kmodes.kprototypes import KPrototypes
from stepmix.stepmix import StepMix
import gower

warnings.filterwarnings("ignore")

# Configuração visual dos gráficos
plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
plt.rcParams['font.sans-serif'] = 'DejaVu Sans'
plt.rcParams['axes.edgecolor'] = '#cccccc'
plt.rcParams['axes.linewidth'] = 0.8

DIR_ATUAL = os.path.dirname(os.path.abspath(__file__))
DIR_PROJETO = os.path.dirname(DIR_ATUAL)

DIR_SAIDA = os.path.join(DIR_PROJETO, "03_Resultados", "comparacao_4_algoritmos")
os.makedirs(DIR_SAIDA, exist_ok=True)

ARQUIVO_CSV = os.path.join(DIR_PROJETO, "01_Dados_e_Geracao", "nodulos_sinteticos_500.csv")
if not os.path.exists(ARQUIVO_CSV):
    ARQUIVO_CSV = "nodulos_sinteticos_500.csv"


def carregar_dados():
    print(f"\n[1] Lendo base de dados sintética: {ARQUIVO_CSV}")
    df = pd.read_csv(ARQUIVO_CSV, sep=";", encoding="utf-8")
    
    colunas_features = [
        'idade',
        'sexo',
        'citologia',
        'usg_tamanho_nodulo_maior',
        'usg_conteudo_nodulo',
        'usg_ecogenicidade_nodulo',
        'usg_contorno_nodulo',
        'usg_formato',
        'usg_halo_nodulo',
        'usg_fluxo_nodulo',
        'usg_microcalcificacoes',
        'usg_linfonodos'
    ]
    # Nota: usg_acr_nodulo é derivado dos 5 descritores acima e fica fora da distância para evitar peso duplicado.
    
    colunas_continuas = ['idade', 'usg_tamanho_nodulo_maior']
    colunas_categoricas = [c for c in colunas_features if c not in colunas_continuas]
    
    df_features = df[colunas_features].copy()
    
    # Máscara booleana para o Gower
    is_cat = [c in colunas_categoricas for c in colunas_features]
    
    print(f"    - Instâncias: {len(df)}")
    print(f"    - Variáveis contínuas ({len(colunas_continuas)}): {colunas_continuas}")
    print(f"    - Variáveis categóricas ({len(colunas_categoricas)}): {colunas_categoricas}")
    
    return df, df_features, colunas_features, colunas_continuas, colunas_categoricas, is_cat


def calcular_gower(df_features, is_cat):
    print("\n[2] Calculando Matriz de Dissimilaridade de Gower...")
    dist_matrix = gower.gower_matrix(df_features, cat_features=is_cat)
    dist_matrix = np.nan_to_num(dist_matrix, nan=0.0)
    np.fill_diagonal(dist_matrix, 0.0)
    print(f"    - Dimensão da matriz: {dist_matrix.shape}")
    return dist_matrix


def executar_kmedoids(dist_matrix, k_range=range(2, 7)):
    print("\n[3] Executando K-Medoids (PAM com Gower)...")
    scores = {}
    modelos = {}
    for k in k_range:
        km = KMedoids(n_clusters=k, metric="precomputed", method="pam", init="build", random_state=42)
        labels = km.fit_predict(dist_matrix)
        sil = silhouette_score(dist_matrix, labels, metric="precomputed")
        scores[k] = sil
        modelos[k] = (labels, km.medoid_indices_)
        print(f"    - k = {k}: Silhueta = {sil:.4f}")
    return scores, modelos


def executar_hierarquico(dist_matrix, k_range=range(2, 7)):
    print("\n[4] Executando Agrupamento Hierárquico (Average Linkage com Gower)...")
    scores = {}
    modelos = {}
    for k in k_range:
        hclust = AgglomerativeClustering(n_clusters=k, metric="precomputed", linkage="average")
        labels = hclust.fit_predict(dist_matrix)
        sil = silhouette_score(dist_matrix, labels, metric="precomputed")
        scores[k] = sil
        modelos[k] = labels
        print(f"    - k = {k}: Silhueta = {sil:.4f}")
    return scores, modelos


def executar_kprototypes(df_features, colunas_features, colunas_categoricas, dist_matrix, k_range=range(2, 7)):
    print("\n[5] Executando K-Prototypes (kmodes)...")
    cat_indices = [colunas_features.index(c) for c in colunas_categoricas]
    
    # Preparar matriz de entrada: padronizar colunas contínuas
    df_proto = df_features.copy()
    scaler = StandardScaler()
    df_proto['idade'] = scaler.fit_transform(df_proto[['idade']])
    df_proto['usg_tamanho_nodulo_maior'] = scaler.fit_transform(df_proto[['usg_tamanho_nodulo_maior']])
    
    X = df_proto.values
    scores_sil = {}
    costs = {}
    modelos = {}
    
    for k in k_range:
        kproto = KPrototypes(n_clusters=k, init='Cao', n_init=10, random_state=42, verbose=0)
        labels = kproto.fit_predict(X, categorical=cat_indices)
        sil = silhouette_score(dist_matrix, labels, metric="precomputed")
        scores_sil[k] = sil
        costs[k] = kproto.cost_
        modelos[k] = labels
        print(f"    - k = {k}: Custo = {kproto.cost_:.2f} | Silhueta (Gower) = {sil:.4f}")
        
    return scores_sil, costs, modelos


def executar_lca(df_features, colunas_continuas, colunas_categoricas, dist_matrix, k_range=range(2, 7)):
    print("\n[6] Executando Análise de Classes Latentes (LCA / StepMix com OrdinalEncoder)...")
    
    scaler = StandardScaler()
    X_cont = scaler.fit_transform(df_features[colunas_continuas])
    
    # Codificação ordinal 0..C-1 exigida pelo modelo categórico do StepMix
    encoder = OrdinalEncoder()
    X_cat = encoder.fit_transform(df_features[colunas_categoricas])
    
    n_cont = X_cont.shape[1]
    n_cat = X_cat.shape[1]
    
    # Matriz concatenada de atributos contínuos + categóricos
    X = np.hstack([X_cont, X_cat])
    
    measurement = {
        'continuas': {'model': 'continuous', 'n_columns': n_cont},
        'categoricas': {'model': 'categorical', 'n_columns': n_cat}
    }
    
    bics = {}
    aics = {}
    sil_scores = {}
    modelos = {}
    
    for k in k_range:
        model = StepMix(
            n_components=k,
            measurement=measurement,
            n_init=20,
            max_iter=1000,
            random_state=42,
            verbose=0
        )
        model.fit(X)
        labels = model.predict(X)
        probs = model.predict_proba(X)
        
        bic_val = model.bic(X)
        aic_val = model.aic(X)
        sil = silhouette_score(dist_matrix, labels, metric="precomputed")
        
        bics[k] = bic_val
        aics[k] = aic_val
        sil_scores[k] = sil
        modelos[k] = (labels, probs)
        
        print(f"    - k = {k}: BIC = {bic_val:.2f} | AIC = {aic_val:.2f} | Silhueta (Gower) = {sil:.4f}")
        
    return bics, aics, sil_scores, modelos


def gerar_graficos_e_tabelas(df_original, dist_matrix, scores_km, scores_hier, scores_kp, costs_kp, bics_lca, aics_lca, sil_lca,
                             labels_km, labels_hier, labels_kp, labels_lca):
    print("\n[7] Consolidando Métricas Comparativas e Avaliação Clínica...")
    
    # Tabela 1: Resumo da Varredura de k
    k_list = list(range(2, 7))
    df_varredura = pd.DataFrame({
        'k': k_list,
        'K-Medoids (Silhueta)': [scores_km[k] for k in k_list],
        'Hierárquico (Silhueta)': [scores_hier[k] for k in k_list],
        'K-Prototypes (Silhueta)': [scores_kp[k] for k in k_list],
        'K-Prototypes (Custo)': [costs_kp[k] for k in k_list],
        'LCA (Silhueta)': [sil_lca[k] for k in k_list],
        'LCA (BIC)': [bics_lca[k] for k in k_list],
        'LCA (AIC)': [aics_lca[k] for k in k_list]
    })
    caminho_varredura = os.path.join(DIR_SAIDA, "varredura_k_4_algoritmos.csv")
    df_varredura.to_csv(caminho_varredura, index=False, sep=";", decimal=",", encoding="utf-8")
    print(f"    - Tabela de varredura salva em: {caminho_varredura}")
    
    # Gráfico 1: Curva de Silhueta Comparativa
    plt.figure(figsize=(9, 5))
    plt.plot(k_list, [scores_km[k] for k in k_list], marker='o', linewidth=2.2, label='K-Medoids (PAM + Gower)', color='#1f77b4')
    plt.plot(k_list, [scores_hier[k] for k in k_list], marker='s', linewidth=2.2, label='Hierárquico (Average Linkage)', color='#2ca02c')
    plt.plot(k_list, [scores_kp[k] for k in k_list], marker='^', linewidth=2.2, label='K-Prototypes', color='#ff7f0e')
    plt.plot(k_list, [sil_lca[k] for k in k_list], marker='d', linewidth=2.2, label='LCA (Classes Latentes)', color='#9467bd')
    plt.axvline(x=3, color='#d62728', linestyle='--', alpha=0.7, label='Partição Ótima (k = 3)')
    plt.title("Comparação da Silhueta Média (Métrica de Gower) entre os 4 Paradigmas", fontsize=12, fontweight='bold', pad=12)
    plt.xlabel("Número de Grupos (k)", fontsize=11)
    plt.ylabel("Coeficiente de Silhueta Médio", fontsize=11)
    plt.xticks(k_list)
    plt.legend(frameon=True, facecolor='white', framealpha=0.9)
    plt.tight_layout()
    caminho_fig_sil = os.path.join(DIR_SAIDA, "comparacao_silhueta_4_algoritmos.png")
    plt.savefig(caminho_fig_sil, dpi=300)
    plt.close()
    print(f"    - Gráfico comparativo de silhueta salvo em: {caminho_fig_sil}")
    
    # Matriz de Concordância Cruzada (Adjusted Rand Index - ARI) para k=3
    algos = {
        'K-Medoids': labels_km,
        'Hierárquico': labels_hier,
        'K-Prototypes': labels_kp,
        'LCA': labels_lca
    }
    
    ari_matrix = pd.DataFrame(index=algos.keys(), columns=algos.keys(), dtype=float)
    for name1, lab1 in algos.items():
        for name2, lab2 in algos.items():
            ari_matrix.loc[name1, name2] = adjusted_rand_score(lab1, lab2)
            
    caminho_ari = os.path.join(DIR_SAIDA, "matriz_concordancia_ari.csv")
    ari_matrix.to_csv(caminho_ari, sep=";", decimal=",", encoding="utf-8")
    print(f"    - Matriz de concordância ARI salva em: {caminho_ari}")
    
    # Tabela 2: Estratificação de Risco Oncológico para k=3 (Cega, sem data leakage)
    df_res = df_original.copy()
    df_res['cluster_kmedoids'] = labels_km
    df_res['cluster_hierarquico'] = labels_hier
    df_res['cluster_kprototypes'] = labels_kp
    df_res['cluster_lca'] = labels_lca
    
    caminho_res_completo = os.path.join(DIR_SAIDA, "nodulos_classificados_4_algoritmos.csv")
    df_res.to_csv(caminho_res_completo, index=False, sep=";", encoding="utf-8")
    print(f"    - Base com labels atribuídos salva em: {caminho_res_completo}")
    
    # Relatório de Risco por Algoritmo
    linhas_risco = []
    for nome_alg, col_cl in [('K-Medoids', 'cluster_kmedoids'),
                             ('Hierárquico', 'cluster_hierarquico'),
                             ('K-Prototypes', 'cluster_kprototypes'),
                             ('LCA', 'cluster_lca')]:
        for cl in sorted(df_res[col_cl].unique()):
            sub = df_res[df_res[col_cl] == cl]
            n_total = len(sub)
            prop = (n_total / len(df_res)) * 100
            n_cancer = (sub['cancer_de_tireoide'] == 1).sum()
            taxa_cancer = (n_cancer / n_total) * 100
            n_com_niftp = (sub['neoplasia_com_niftp'] == 1).sum() if 'neoplasia_com_niftp' in sub.columns else n_cancer
            taxa_com_niftp = (n_com_niftp / n_total) * 100
            n_bethesda4 = (sub['citologia'] == 4).sum()
            prop_b4 = (n_bethesda4 / n_total) * 100
            
            linhas_risco.append({
                'Algoritmo': nome_alg,
                'Cluster': f"Cluster {cl}",
                'N_Pacientes': n_total,
                'Proporcao (%)': round(prop, 1),
                'Malignidade_Sem_NIFTP (%)': round(taxa_cancer, 1),
                'Neoplasia_Com_NIFTP (%)': round(taxa_com_niftp, 1),
                'Bethesda_IV (%)': round(prop_b4, 1),
                'Idade_Media': round(sub['idade'].mean(), 1),
                'Tamanho_Medio_cm': round(sub['usg_tamanho_nodulo_maior'].mean(), 2)
            })
            
    df_risco = pd.DataFrame(linhas_risco)
    caminho_risco = os.path.join(DIR_SAIDA, "estratificacao_risco_4_algoritmos.csv")
    df_risco.to_csv(caminho_risco, index=False, sep=";", decimal=",", encoding="utf-8")
    print(f"    - Estratificação oncológica comparativa salva em: {caminho_risco}")
    
    return df_varredura, ari_matrix, df_risco


def main():
    print("=" * 78)
    print("INICIANDO EXECUÇÃO EXPERIMENTAL COMPLETA: 4 ALGORITMOS DE CLUSTERING")
    print("=" * 78)
    
    df, df_features, colunas_features, colunas_continuas, colunas_categoricas, is_cat = carregar_dados()
    dist_matrix = calcular_gower(df_features, is_cat)
    
    # 1. K-Medoids
    scores_km, modelos_km = executar_kmedoids(dist_matrix)
    labels_km_3 = modelos_km[3][0]
    
    # 2. Hierárquico
    scores_hier, modelos_hier = executar_hierarquico(dist_matrix)
    labels_hier_3 = modelos_hier[3]
    
    # 3. K-Prototypes
    scores_kp, costs_kp, modelos_kp = executar_kprototypes(df_features, colunas_features, colunas_categoricas, dist_matrix)
    labels_kp_3 = modelos_kp[3]
    
    # 4. LCA
    bics_lca, aics_lca, sil_lca, modelos_lca = executar_lca(df_features, colunas_continuas, colunas_categoricas, dist_matrix)
    labels_lca_3 = modelos_lca[3][0]
    
    # Consolidação
    df_varredura, ari_matrix, df_risco = gerar_graficos_e_tabelas(
        df, dist_matrix, scores_km, scores_hier, scores_kp, costs_kp, bics_lca, aics_lca, sil_lca,
        labels_km_3, labels_hier_3, labels_kp_3, labels_lca_3
    )
    
    print("\n" + "=" * 78)
    print("EXPERIMENTO CONCLUÍDO COM SUCESSO!")
    print(f"Todos os artefatos foram gerados em: {DIR_SAIDA}")
    print("=" * 78)

if __name__ == "__main__":
    main()
