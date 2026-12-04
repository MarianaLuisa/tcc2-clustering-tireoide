# Relatório Técnico de Validação da Base Sintética de Tireoide

**Data da Execução:** 03/12/2026 18:22:16  
**Base Analisada:** `nodulos_com_clusters_atribuidos.csv` (500 instâncias)  
**Referências de Apoio:** Chen et al. (2021) / *Nature Biomedical Engineering*, El Emam (2020), ACR TI-RADS (Tessler et al. 2017) e Sistema Bethesda (Cibas e Ali 2017).

---

## 1. Quadro Resumo Compilado de Validação

| Categoria                          | Teste / Métrica                                                   | Valor Obtido                             | Limiar de Sucesso                                                | Status                    | Fonte / Referência                                                      |
|:-----------------------------------|:------------------------------------------------------------------|:-----------------------------------------|:-----------------------------------------------------------------|:--------------------------|:------------------------------------------------------------------------|
| Consistência Clínica               | Limites Biológicos de Idade [18, 100]                             | 0.00% violações                          | 0,00% de violações                                               | APROVADO                  | Premissa definida pelos autores                                         |
| Consistência Clínica               | Limites Físicos de Tamanho USG [0,5; 10,0 cm]                     | 0.00% violações                          | 0,00% de violações                                               | APROVADO                  | Premissa definida pelos autores                                         |
| Consistência Clínica               | Confinamento Bethesda Indeterminado (III e IV)                    | 0.00% fora do escopo                     | 0,00% fora do escopo                                             | APROVADO                  | Sistema Bethesda (Cibas & Ali 2017)                                     |
| Consistência Clínica               | Conformidade 100% Pontuação ACR TI-RADS (TR1–TR5)                 | 0.00% divergências (0/500)               | 0,00% de divergências                                            | APROVADO                  | ACR TI-RADS White Paper (Tessler et al. 2017)                           |
| Verificação do Gerador             | Kolmogorov-Smirnov (KS-Test) na Idade                             | KS = 0.0337 (p = 0.6100)                 | p-valor > 0,05 (distribuições indistinguíveis)                   | APROVADO                  | Premissa dos autores, compatível com He et al. (2017) e Larouche et al. (2020) |
| Fidelidade Univariada              | Distância de Wasserstein (Idade)                                  | W = 0.8546 anos                          | W < 2,00 anos de discrepância                                    | APROVADO                  | Chen et al. (2021) / Nat. Biomed. Eng.                                  |
| Fidelidade Univariada              | TVD e Qui-Quadrado (Sexo: 85% F / 15% M)                          | TVD = 0.0260 (p = 0.1035)                | TVD < 0,05 e p-valor > 0,05                                      | APROVADO                  | Diretrizes ATA (Haugen et al. 2016)                                     |
| Fidelidade Univariada              | TVD e Qui-Quadrado (Bethesda III vs IV)                           | TVD = 0.0040 (p = 0.8580)                | TVD < 0,05 e p-valor > 0,05                                      | APROVADO                  | Sistema Bethesda (Cibas & Ali 2017)                                     |
| Fidelidade Multivariada            | V de Cramér (Microcalcificações x ACR TI-RADS)                    | V = 0.8123                               | V > 0,40 (Associação forte documentada)                          | APROVADO                  | ACR TI-RADS (Tessler et al. 2017)                                       |
| Fidelidade Multivariada            | V de Cramér (Margens x Ecogenicidade)                             | V = 0.4241                               | V > 0,30 (Covariância morfológica de alto risco)                 | APROVADO                  | Negrelli et al. (2025) / Cancers                                        |
| Utilidade Clínica                  | Qui-Quadrado (Clusters x Câncer Histopatológico)                  | Chi2 = 135.87 (p = 3.1334e-30)           | p-valor < 0,001 (Separação oncológica altamente significativa)   | APROVADO                  | Validação interna sobre desfecho sintético                              |
| Utilidade Exploratória (Sintética) | Odds Ratio (Cluster Alto Risco vs Cluster Baixo Risco)            | OR = 27.36                               | OR > 10,0 (Gradiente pronunciado no cenário sintético)           | APROVADO                  | Premissa definida pelos autores                                         |
| Utilidade Exploratória (Sintética) | Taxa Global de Malignidade Sintética (sem NIFTP)                  | 24.6%                                    | Intervalo [20,0%; 30,0%] (Cibas & Ali 2017; Durante et al. 2018) | APROVADO                  | Cibas & Ali (2017); Durante et al. (2018)                               |
| Estabilidade Estrutural            | Adjusted Rand Index Médio (Subamostragem 50x / 80% sem reposição) | ARI = 0.6859 (dp = 0.2803; 10/50 < 0,50) | ARI > 0,70 (Partição estável e reprodutível)                     | MODERADO (Abaixo de 0,70) | Premissa definida pelos autores (base conceitual em Jansen et al. 2026) |
| Privacidade e Diversidade          | Taxa de Perfis Clínicos Únicos                                    | 99.8% (499/500 perfis)                   | Taxa > 90,0% (Ausência de clones / Alta diversidade)             | APROVADO                  | El Emam (2020) / Guide to Synthetic Data                                |
| Privacidade e Diversidade          | Risco de Reidentificação de Prontuário Real (LGPD)                | Risco Zero (Geração Estocástica Ex Novo) | Isolamento estrito de dados sensíveis                            | APROVADO                  | LGPD (Lei 13.709/2018) / Res. CNS 466/2012                              |

---

## 2. Síntese dos Resultados por Dimensão Metodológica

### A. Consistência e Plausibilidade Clínica (*Sanity Checks*)
Todos os 500 registros sintéticos respeitam os limites paramétricos de idade e tamanho definidos na simulação. Não houve violação às regras determinísticas de pontuação cumulativa do **ACR TI-RADS (2017)**, e 100% dos casos pertencem às categorias de citologia indeterminada (Bethesda III e IV).

### B. Aderência Estatística Univariada (*Fidelity*)
As distribuições univariadas de idade, sexo e categorias Bethesda aderem aos parâmetros programados na simulação (com inspiração epidemiológica em *Durante et al. 2018*, *Haugen et al. 2016* e *Cibas e Ali 2017*), com Distância de Wasserstein igual a 0.85 anos na idade (abaixo do limiar de 2,00 anos).

### C. Coerência Multivariada na Simulação (*Associations*)
O teste de V de Cramér mostrou associação esperada entre microcalcificações e a pontuação ACR TI-RADS calculada ($V = 0.8123$), refletindo a soma determinística de pontos definida pelo sistema.

### D. Confronto Exploratório com o Desfecho Sintético
O confronto exploratório dos clusters com o desfecho simulado (mantido oculto no agrupamento) indicou associação significativa no teste Qui-Quadrado ($\chi^2 = 135.87, p < 0,001$) e razão de chances de $\text{OR} = 27.36$ entre os grupos extremos. Por se tratar de dados sintéticos, esses achados demonstram consistência de prova de conceito, e não suporte direto à decisão clínica.

### E. Estabilidade de Agrupamento (*Subsampling Stability*)
Nas 50 repetições de subamostragem sem reposição com 80% da amostra (inicialização `build`), o Adjusted Rand Index médio foi de $\text{ARI} = 0.6859$ (dp = 0.2803; 10/50 rodadas abaixo de 0,50), indicando estabilidade moderada e variável da partição na base sintética; isso não equivale à descoberta de estruturas biológicas independentes.

### F. Privacidade e Conformidade com a LGPD (*Zero Disclosure Risk*)
A base apresentou 99.8% de perfis sintéticos distintos, sem clonagem exata de registros e sem uso de prontuários reais, em conformidade com a LGPD e a Resolução CNS nº 466/2012.
