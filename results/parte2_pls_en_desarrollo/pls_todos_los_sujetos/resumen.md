# PLS cerebro–cuerpo en la cohorte de Jacobianos — RESULTADO PRELIMINAR

> 🚧 Parte II en desarrollo. N pequeño: interpretar con cautela. Sin datos por sujeto.

- N = 29 (17 Sano_Estable, 12 Progresion_CDR3; 18 mujeres, 11 hombres)
- X (cerebro): J_hipocampo_mediano, Log_J_mediano, Pct_Atrofia_J085
- Y (cuerpo): Age, BMI, MAP, APOE4_carrier, Hypertension, Diabetes
- 1000 permutaciones, 1000 bootstraps, CV 80/20 × 100 (p con 100 permutaciones)

## Variables latentes

| LV | % cov | p perm | r scores | r CV | p CV |
|---|---|---|---|---|---|
| LV1 | 83.0 | 0.255 | 0.51 | 0.26 | 0.119 |
| LV2 | 17.0 | 0.219 | 0.39 | -0.05 | 0.644 |
| LV3 | 0.0 | 0.197 | 0.34 | -0.29 | 0.960 |

## Cargas LV1

| Bloque | Variable | Carga | IC 95 % | Estable |
|---|---|---|---|---|
| X | J_hipocampo_mediano | -0.53 | [-0.79, -0.22] | no (BSR -2.2) |
| X | Log_J_mediano | -0.53 | [-0.79, -0.22] | no (BSR -2.2) |
| X | Pct_Atrofia_J085 | +0.18 | [-0.22, +0.63] | no (BSR +0.8) |
| Y | Age | -0.15 | [-0.56, +0.20] | no |
| Y | BMI | -0.10 | [-0.40, +0.24] | no |
| Y | MAP | +0.38 | [+0.16, +0.60] | sí |
| Y | APOE4_carrier | -0.03 | [-0.26, +0.29] | no |
| Y | Hypertension | +0.04 | [-0.30, +0.45] | no |
| Y | Diabetes | -0.35 | [-0.68, +0.00] | no |

## Cargas LV2

| Bloque | Variable | Carga | IC 95 % | Estable |
|---|---|---|---|---|
| X | J_hipocampo_mediano | +0.06 | [-0.45, +0.33] | no (BSR +0.4) |
| X | Log_J_mediano | +0.05 | [-0.45, +0.32] | no (BSR +0.5) |
| X | Pct_Atrofia_J085 | +0.32 | [-0.09, +0.66] | no (BSR +2.3) |
| Y | Age | +0.07 | [-0.34, +0.49] | no |
| Y | BMI | +0.20 | [-0.17, +0.45] | no |
| Y | MAP | +0.26 | [-0.12, +0.61] | no |
| Y | APOE4_carrier | -0.02 | [-0.32, +0.29] | no |
| Y | Hypertension | +0.19 | [-0.11, +0.53] | no |
| Y | Diabetes | +0.22 | [-0.22, +0.67] | no |

## Cargas LV3

| Bloque | Variable | Carga | IC 95 % | Estable |
|---|---|---|---|---|
| X | J_hipocampo_mediano | +0.00 | [-0.39, +0.44] | no (BSR +1.6) |
| X | Log_J_mediano | -0.00 | [-0.39, +0.44] | no (BSR -2.3) |
| X | Pct_Atrofia_J085 | -0.00 | [-0.40, +0.35] | no (BSR -0.0) |
| Y | Age | +0.27 | [-0.14, +0.59] | no |
| Y | BMI | -0.09 | [-0.36, +0.38] | no |
| Y | MAP | +0.05 | [-0.55, +0.58] | no |
| Y | APOE4_carrier | -0.23 | [-0.43, +0.13] | no |
| Y | Hypertension | -0.07 | [-0.39, +0.43] | no |
| Y | Diabetes | -0.03 | [-0.44, +0.70] | no |

## Descriptivos por grupo (media ± DE)

| Variable | Sano_Estable | Progresion_CDR3 | Mann-Whitney p |
|---|---|---|---|
| J_hipocampo_mediano | 1 ± 0.00078 | 0.999 ± 0.0023 | 0.341 |
| Log_J_mediano | -0.000399 ± 0.00078 | -0.00103 ± 0.0023 | 0.341 |
| Pct_Atrofia_J085 | 8.69 ± 5 | 10.7 ± 7.6 | 0.982 |
| Age | 62.8 ± 8 | 75.2 ± 8.1 | 0.001 |
| BMI | 25.8 ± 5.4 | 27.4 ± 3.8 | 0.413 |
| MAP | 89.2 ± 10 | 90.5 ± 8.3 | 0.438 |
| APOE4_carrier | 0.353 ± 0.49 | 0.167 ± 0.39 | 0.290 |
| Hypertension | 0.471 ± 0.51 | 0.667 ± 0.49 | 0.316 |
| Diabetes | 0.118 ± 0.33 | 0.0833 ± 0.29 | 0.801 |
