# Análise de Recuperação dos Perfis Latentes e Sensibilidade (30 Sementes)

## 1. Resultados na Semente Principal (seed = 42)
- **ARI LCA (`StepMix`, $k=3$) vs. perfis:** `0.8708`
- **ARI ACR TI-RADS agrupado (`TR1-TR3`, `TR4`, `TR5`) vs. perfis:** `0.5322`
- **ARI K-Medoids (`PAM` + Gower, $k=3$) vs. perfis:** `0.4160`
- **BIC da LCA:** $k=2$: `8647.52` | $k=3$: `8533.44` | $k=4$: `8597.20`

## 2. Análise de Sensibilidade (30 sementes independentes: 0 a 29)
- **ARI médio LCA:** `0.8597` (desvio-padrão = `0.0258`)
- **ARI médio K-Medoids:** `0.5157` (desvio-padrão = `0.0852`)
- **ARI médio ACR TI-RADS:** `0.5171` (desvio-padrão = `0.0413`)
- **Seleção pelo mínimo do BIC:** $k=3$ selecionado em **30/30** sementes
