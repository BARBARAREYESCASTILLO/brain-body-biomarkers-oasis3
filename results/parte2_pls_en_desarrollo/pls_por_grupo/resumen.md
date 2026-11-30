# PLS cerebro–cuerpo por grupo (adaptación de Farahani et al.) — RESULTADO PRELIMINAR

> Parte II en desarrollo. N pequeño por grupo: interpretar con cautela. Sin datos por sujeto.

- X (cerebro): Log_J_mediano, Pct_Atrofia_J085 · Y (cuerpo): Age, BMI, MAP, APOE4_carrier, Hypertension, Diabetes
- pyls `behavioral_pls`: 1000 permutaciones de sujetos, 1000 bootstraps (sin remuestreos con columnas constantes), seed 0. Cargas X con IC desde el PLS invertido (Y, X), como en Farahani.

## Sanos estables (n = 17: 13 mujeres, 4 hombres)

| LV | % varianza | p perm | r (Pearson) | ρ (Spearman) |
|---|---|---|---|---|
| LV1 | 96.8 | 0.108 | 0.66 | 0.62 |
| LV2 | 3.2 | 0.980 | 0.44 | 0.50 |

**LV1 — cargas** (IC 95 % bootstrap; * = no cruza 0)

| Bloque | Variable | Carga | IC 95 % |
|---|---|---|---|
| X | Log_J_mediano | +0.56 * | [+0.31, +0.81] |
| X | Pct_Atrofia_J085 | -0.70 * | [-0.85, -0.38] |
| Y | Age | +0.44 * | [+0.06, +0.81] |
| Y | BMI | +0.02 | [-0.38, +0.36] |
| Y | MAP | -0.39 | [-0.81, +0.17] |
| Y | APOE4_carrier | -0.11 | [-0.62, +0.30] |
| Y | Hypertension | -0.14 | [-0.54, +0.39] |
| Y | Diabetes | +0.22 | [-0.03, +0.46] |

**LV1 — scores por sexo** (Mann–Whitney)

| Score | Mujeres | Hombres | p |
|---|---|---|---|
| Cerebro (X) | +0.02 ± 1.40 | -0.07 ± 1.46 | 0.956 |
| Cuerpo (Y) | -0.07 ± 1.11 | +0.24 ± 0.55 | 0.477 |

**LV2 — cargas** (IC 95 % bootstrap; * = no cruza 0)

| Bloque | Variable | Carga | IC 95 % |
|---|---|---|---|
| X | Log_J_mediano | +0.13 | [-0.36, +0.48] |
| X | Pct_Atrofia_J085 | +0.10 | [-0.32, +0.49] |
| Y | Age | +0.01 | [-0.48, +0.31] |
| Y | BMI | +0.41 * | [+0.13, +0.65] |
| Y | MAP | +0.04 | [-0.36, +0.35] |
| Y | APOE4_carrier | +0.13 | [-0.36, +0.49] |
| Y | Hypertension | -0.05 | [-0.44, +0.58] |
| Y | Diabetes | +0.04 | [-0.71, +0.66] |

**LV2 — scores por sexo** (Mann–Whitney)

| Score | Mujeres | Hombres | p |
|---|---|---|---|
| Cerebro (X) | -0.01 ± 0.42 | +0.03 ± 0.21 | 1.000 |
| Cuerpo (Y) | +0.03 ± 1.14 | -0.11 ± 0.45 | 0.956 |

## Conversores (n = 12: 5 mujeres, 7 hombres)

| LV | % varianza | p perm | r (Pearson) | ρ (Spearman) |
|---|---|---|---|---|
| LV1 | 79.1 | 0.168 | 0.87 | 0.58 |
| LV2 | 20.9 | 0.730 | 0.39 | 0.23 |

**LV1 — cargas** (IC 95 % bootstrap; * = no cruza 0)

| Bloque | Variable | Carga | IC 95 % |
|---|---|---|---|
| X | Log_J_mediano | +0.68 * | [+0.06, +0.91] |
| X | Pct_Atrofia_J085 | +0.26 | [-0.54, +0.72] |
| Y | Age | +0.57 | [-0.01, +0.82] |
| Y | BMI | +0.35 | [-0.52, +0.71] |
| Y | MAP | -0.40 * | [-0.77, -0.16] |
| Y | APOE4_carrier | -0.06 | [-0.39, +0.35] |
| Y | Hypertension | +0.18 | [-0.53, +0.56] |
| Y | Diabetes | +0.84 | [-0.00, +0.98] |

**LV1 — scores por sexo** (Mann–Whitney)

| Score | Mujeres | Hombres | p |
|---|---|---|---|
| Cerebro (X) | -0.29 ± 0.49 | +0.21 ± 1.01 | 0.530 |
| Cuerpo (Y) | -0.17 ± 0.87 | +0.12 ± 1.66 | 1.000 |

**LV2 — cargas** (IC 95 % bootstrap; * = no cruza 0)

| Bloque | Variable | Carga | IC 95 % |
|---|---|---|---|
| X | Log_J_mediano | -0.16 | [-0.67, +0.36] |
| X | Pct_Atrofia_J085 | +0.41 | [-0.03, +0.77] |
| Y | Age | +0.01 | [-0.42, +0.43] |
| Y | BMI | +0.05 | [-0.36, +0.50] |
| Y | MAP | +0.39 | [-0.06, +0.80] |
| Y | APOE4_carrier | -0.14 | [-0.52, +0.29] |
| Y | Hypertension | +0.09 | [-0.60, +0.78] |
| Y | Diabetes | +0.13 | [-0.05, +0.56] |

**LV2 — scores por sexo** (Mann–Whitney)

| Score | Mujeres | Hombres | p |
|---|---|---|---|
| Cerebro (X) | +0.10 ± 0.95 | -0.07 ± 1.32 | 0.639 |
| Cuerpo (Y) | +0.20 ± 0.67 | -0.14 ± 1.44 | 0.876 |

