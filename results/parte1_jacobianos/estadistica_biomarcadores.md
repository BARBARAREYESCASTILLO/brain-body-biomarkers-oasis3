# Parte I — Resultados cuantitativos

N = 29 (17 Sano_Estable, 12 conversores (Progresion_CDR3)). Media ± DE; prueba U de Mann-Whitney bilateral; r_rb = correlación biserial de rangos (positiva = mayor en conversores).

## Control de calidad de los Jacobianos

- Estado APROBADO: 29 de 29
- Inversiones topológicas (J ≤ 0): 0
- J mínimo: 0.100 – 0.480 · J máximo: 1.96 – 14.94
- J medio sobre el volumen con J > 0.1: 1.0000 ± 0.0e+00 (≈ 1 en todos: el promedio incluye el fondo, donde el volumen total se conserva)

## Biomarcadores Jacobianos y referencia FreeSurfer

| Variable | Sano_Estable | Conversor | U | p | r_rb |
|---|---|---|---|---|---|
| J_hipocampo_mediano | 0.9996 ± 0.00078 | 0.999 ± 0.0023 | 124 | 0.341 | -0.22 |
| Log_J_mediano | -0.0003995 ± 0.00078 | -0.001034 ± 0.0023 | 124 | 0.341 | -0.22 |
| Pct_Atrofia_J085 | 8.693 ± 5 | 10.72 ± 7.6 | 101 | 0.982 | +0.01 |
| Hippo_norm | 0.005502 ± 0.0007 | 0.004212 ± 0.00058 | 190 | 0.000 | -0.86 |
| Anios_seguimiento | 7.125 ± 3.5 | 5.008 ± 3.4 | 139 | 0.106 | -0.36 |

## Correlación de Spearman con Hippo_norm (FreeSurfer) y con los años de seguimiento

| Biomarcador | ρ con Hippo_norm | p | ρ con años de seguimiento | p |
|---|---|---|---|---|
| J_hipocampo_mediano | +0.09 | 0.640 | -0.22 | 0.242 |
| Log_J_mediano | +0.09 | 0.640 | -0.22 | 0.242 |
| Pct_Atrofia_J085 | +0.02 | 0.927 | +0.50 | 0.006 |

Redundancia: ρ(J_hipocampo_mediano, Log_J_mediano) = 1.000 (mediana(log J) = log(mediana J)).

## Distribución de J por grupo (tabla de QC)

| Variable | Sano_Estable | Conversor | p |
|---|---|---|---|
| Pct_Atrofia_Severa_J0.85 | 8.69 ± 4.97 | 10.72 ± 7.63 | 0.982 |
| Pct_Expansion_J1.15 | 8.05 ± 3.90 | 9.63 ± 6.11 | 0.877 |
| Pct_Tejido_Estable | 61.79 ± 10.11 | 56.07 ± 16.80 | 0.642 |
