# Metodologia Computacional — Análise de Nódulos de Tireoide com Citologia Indeterminada (TCC II)

Este diretório reúne exclusivamente os dados sintéticos, scripts em Python e resultados experimentais utilizados na metodologia do Trabalho de Conclusão de Curso (Bacharelado em Informática Biomédica — UFCSPA).

## Estrutura do Diretório

```text
Metodologia_Scripts_Resultados/
├── 01_Dados_e_Geracao/
│   ├── gerar_dados_sinteticos.py      # Geração da base sintética (500 nódulos, seed=42)
│   ├── nodulos_sinteticos_500.csv     # Base analítica gerada (13 atributos + desfecho oculto)
│   └── requirements.txt               # Dependências Python do ambiente
├── 02_Scripts_Clustering/
│   ├── pipeline_clustering.py             # Pipeline K-Medoids (Gower), Hierárquico, PCA e MDS
│   ├── executar_comparacao_algoritmos.py  # Comparação dos 4 paradigmas (k=2..6) e ARI
│   ├── executar_analise_perfis_e_sementes.py # Recuperação dos perfis latentes (seed 42 e 30 sementes)
│   ├── executar_composicao_grupos.py      # Composição dos grupos frente aos perfis, R² e AIC/BIC
│   └── executar_testes_validacao.py       # Checagens de consistência clínica, diversidade e estabilidade
└── 03_Resultados/
    ├── comparacao_4_algoritmos/       # Métricas e estratificação dos 4 algoritmos
    └── kmedoids_e_figuras/            # Figuras principais e perfis clínicos (K-Medoids)
```

## Ambiente e Dependências

Instale as bibliotecas necessárias em um ambiente Python:

```bash
pip install -r 01_Dados_e_Geracao/requirements.txt
```

Principais bibliotecas utilizadas: `numpy`, `pandas`, `gower`, `scikit-learn`, `scikit-learn-extra`, `scipy`, `kmodes`, `stepmix` e `matplotlib`.

## Ordem de Execução

1. **Geração da base sintética (`500` nódulos, 3 perfis latentes, `random_state=42`):**
   ```bash
   python 01_Dados_e_Geracao/gerar_dados_sinteticos.py 500
   ```
2. **Pipeline principal (Gower + K-Medoids + Hierárquico + PCA/MDS):**
   ```bash
   python 02_Scripts_Clustering/pipeline_clustering.py
   ```
3. **Comparação metodológica dos 4 paradigmas (K-Medoids, Hierárquico, K-Prototypes e LCA):**
   ```bash
   python 02_Scripts_Clustering/executar_comparacao_algoritmos.py
   ```
4. **Análise complementar de recuperação dos perfis latentes (semente 42 e 30 sementes):**
   ```bash
   python 02_Scripts_Clustering/executar_analise_perfis_e_sementes.py
   ```
5. **Composição detalhada dos grupos, métricas R² e critérios AIC/BIC:**
   ```bash
   python 02_Scripts_Clustering/executar_composicao_grupos.py
   ```
6. **Suíte de validação e estabilidade (`init='build'`):**
   ```bash
   python 02_Scripts_Clustering/executar_testes_validacao.py
   ```

> **Nota sobre validação cega:** A variável de desfecho histopatológico (`cancer_de_tireoide`) é isolada antes do cálculo da Matriz de Dissimilaridade de Gower e da execução de todos os algoritmos, sendo utilizada apenas *a posteriori* para validação externa das taxas de malignidade por cluster.

## Principais Resultados Armazenados

* `03_Resultados/comparacao_4_algoritmos/varredura_k_4_algoritmos.csv`: Silhueta Média, Custo (K-Prototypes) e BIC/AIC (LCA) para $k \in [2, 6]$.
* `03_Resultados/comparacao_4_algoritmos/estratificacao_risco_4_algoritmos.csv`: distribuição de nódulos e taxa de malignidade por cluster em $k = 3$ para cada algoritmo.
* `03_Resultados/comparacao_4_algoritmos/matriz_concordancia_ari.csv`: Índice de Rand Ajustado (ARI) entre os quatro paradigmas.
* `03_Resultados/comparacao_4_algoritmos/perfis_latentes_semente_42.csv`: perfis latentes geradores da semente 42 salvos em arquivo separado (mantidos fora de `nodulos_sinteticos_500.csv`).
* `03_Resultados/comparacao_4_algoritmos/sensibilidade_30_sementes.csv`: ARI frente aos perfis latentes e seleção por BIC em 30 sementes independentes (0 a 29).
* `03_Resultados/kmedoids_e_figuras/`: curvas de silhueta, dendrograma hierárquico, projeções PCA/MDS e perfil clínico detalhado dos clusters do K-Medoids.
