# Composição dos Grupos e Métricas Complementares (Semente 42)

## 1. Perfis Geradores Realizados
- **Perfil 1:** n = 207 | malignidade estrita = 7.7%
- **Perfil 2:** n = 162 | malignidade estrita = 10.5%
- **Perfil 3:** n = 131 | malignidade estrita = 68.7%
- **Malignidade estrita em Bethesda III:** 23.8%

## 2. K-Medoids (k=3) x Perfis Latentes

|   cluster_kmedoids |   1 |   2 |   3 |
|-------------------:|----:|----:|----:|
|                  0 |  37 | 114 |  38 |
|                  1 | 170 |  45 |   0 |
|                  2 |   0 |   3 |  93 |

### Carcinomas estritos por perfil dentro de cada cluster do K-Medoids

|   cluster_kmedoids |   1 |   2 |   3 |
|-------------------:|----:|----:|----:|
|                  0 |   5 |  12 |  24 |
|                  1 |  11 |   5 |   0 |
|                  2 |   0 |   0 |  66 |

## 3. LCA (k=3) x Perfis Latentes

|   cluster_lca |   1 |   2 |   3 |
|--------------:|----:|----:|----:|
|             0 |   0 |   0 | 130 |
|             1 | 197 |  10 |   0 |
|             2 |  10 | 152 |   1 |

## 4. Variância Explicada (R²) por Variáveis Contínuas e ARI do K-Prototypes
- **K-Prototypes ARI vs. perfis:** `0.0493`
- **K-Prototypes R² (idade / diâmetro):** `51.4%` / `58.9%`
- **K-Medoids R² (idade / diâmetro):** `0.1%` / `12.4%`

## 5. Critérios AIC e BIC da LCA (StepMix, seed=42)

|   k |     AIC |     BIC |
|----:|--------:|--------:|
|   2 | 8483.15 | 8647.52 |
|   3 | 8284.78 | 8533.44 |
|   4 | 8264.24 | 8597.2  |
