# PLS cerebro–cuerpo por sexo (como Farahani et al.) — RESULTADO PRELIMINAR

- X: Log_J_mediano, Pct_Atrofia_J085 · Y: Age, BMI, MAP, APOE4_carrier, Hypertension, Diabetes
- pyls `behavioral_pls`, 1000 permutaciones y 1000 bootstraps; sanos y conversores juntos en cada sexo.

## Hombres (n = 11: 4 sanos, 7 conversores)

| LV | % varianza | p perm | r |
|---|---|---|---|
| LV1 | 78.8 | 0.223 | 0.87 |
| LV2 | 21.2 | 0.689 | 0.39 |

**Cargas LV1** (IC 95 % bootstrap; * = no cruza 0)

| Bloque | Variable | Carga | IC 95 % |
|---|---|---|---|
| X | Log_J_mediano | +0.57 * | [+0.45, +0.97] |
| X | Pct_Atrofia_J085 | +0.40 * | [+0.23, +0.87] |
| Y | Age | +0.39 * | [+0.27, +0.88] |
| Y | BMI | +0.58 * | [+0.47, +0.90] |
| Y | MAP | -0.20 | [-0.60, +0.04] |
| Y | APOE4_carrier | -0.09 | [-0.29, +0.00] |
| Y | Hypertension | +0.43 * | [+0.23, +0.96] |
| Y | Diabetes | +0.94 * | [+0.91, +0.99] |

## Mujeres (n = 18: 13 sanos, 5 conversores)

| LV | % varianza | p perm | r |
|---|---|---|---|
| LV1 | 95.6 | 0.048 | 0.62 |
| LV2 | 4.4 | 0.976 | 0.39 |

**Cargas LV1** (IC 95 % bootstrap; * = no cruza 0)

| Bloque | Variable | Carga | IC 95 % |
|---|---|---|---|
| X | Log_J_mediano | -0.56 * | [-0.75, -0.36] |
| X | Pct_Atrofia_J085 | +0.61 * | [+0.20, +0.84] |
| Y | Age | +0.04 | [-0.52, +0.48] |
| Y | BMI | -0.06 | [-0.50, +0.33] |
| Y | MAP | +0.56 * | [+0.18, +0.82] |
| Y | APOE4_carrier | +0.05 | [-0.36, +0.55] |
| Y | Hypertension | +0.35 * | [+0.00, +0.63] |
| Y | Diabetes | -0.25 | [-0.50, +0.00] |

