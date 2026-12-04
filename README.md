# Análise do Comportamento de Nódulos de Tireoide com Citologia Indeterminada por Meio de Algoritmos de Agrupamento de Dados

Código, base sintética e resultados do Trabalho de Conclusão de Curso de Mariana Luísa Gonçalves da Silva (Bacharelado em Informática Biomédica, UFCSPA, 2026). Orientação: Profa. Dra. Ana Trindade Winck. Coorientação: Profa. Dra. Lenara Golbert e Me. Luciano Costa Blomberg.

Os dados são **sintéticos**: foram gerados a partir de premissas definidas pelos autores, inspiradas no ACR TI-RADS, no Sistema Bethesda e nas diretrizes da ATA. Não há dados de pacientes reais neste repositório. Os resultados mostram a capacidade dos algoritmos de recuperar perfis simulados, e não uma descoberta clínica.

## Estrutura do Diretório

```text
tcc2-clustering-tireoide/
├── 01_Dados_e_Geracao/
│   ├── gerar_dados_sinteticos.py      # Geração da base sintética (500 nódulos, seed=42)
│   └── nodulos_sinteticos_500.csv     # Base gerada: 12 atributos usados no agrupamento,
│                                      # escore ACR TI-RADS (só descritivo) e desfechos ocultos
├── 02_Scripts_Clustering/
│   ├── pipeline_clustering.py             # Pipeline K-Medoids (Gower), Hierárquico, PCA e MDS
│   ├── executar_comparacao_algoritmos.py  # Comparação dos 4 paradigmas (k=2..6) e ARI
│   ├── executar_analise_perfis_e_sementes.py # Recuperação dos perfis latentes (seed 42 e 30 sementes)
│   ├── executar_composicao_grupos.py      # Composição dos grupos frente aos perfis, R² e AIC/BIC
│   └── executar_testes_validacao.py       # Checagens de consistência clínica, diversidade e estabilidade
└── 03_Resultados/
    ├── comparacao_4_algoritmos/       # Métricas e estratificação dos 4 algoritmos
    └── kmedoids_e_figuras/            # Figuras, perfis clínicos (K-Medoids) e relatório de validação
requirements.txt                       # Dependências Python (versões usadas no TCC)
```

## Ambiente e Dependências

Instale as bibliotecas necessárias em um ambiente Python:

```bash
pip install -r requirements.txt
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

## Correspondência com o artigo (Capítulo 4 do TCC)

Em `comparacao_4_algoritmos/` e em `nodulos_com_clusters_atribuidos.csv`, a coluna de cluster começa em 0; o artigo numera a partir de 1, como `perfil_clinico_clusters.csv`. No K-Medoids ($k = 3$):

| Arquivos com início em 0 | Artigo e `perfil_clinico_clusters.csv` | Interpretação | Nódulos | Malignidade sem / com NIFTP |
|---|---|---|---|---|
| Cluster 1 | Cluster 2 | Baixo Risco | 215 (43,0%) | 7,4% / 9,8% |
| Cluster 0 | Cluster 1 | Padrão Folicular | 189 (37,8%) | 21,7% / 30,2% |
| Cluster 2 | Cluster 3 | Alto Risco | 96 (19,2%) | 68,8% / 68,8% |

Na comparação com os perfis simulados em 30 sementes, a LCA obteve ARI médio de 0,86 e o K-Medoids de 0,52 (`03_Resultados/comparacao_4_algoritmos/resumo_analise_perfis_e_sementes.md`).

## Como citar

SILVA, M. L. G. **Análise do comportamento de nódulos de tireoide com citologia indeterminada por meio de algoritmos de agrupamento de dados**. Trabalho de Conclusão de Curso (Bacharelado em Informática Biomédica) – Universidade Federal de Ciências da Saúde de Porto Alegre, Porto Alegre, 2026.
