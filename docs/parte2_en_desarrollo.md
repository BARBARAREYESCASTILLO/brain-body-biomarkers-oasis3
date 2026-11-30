# Parte II – Evaluación cerebro–cuerpo con PLS

## Objetivo

Evaluar los biomarcadores cerebrales de la Parte I junto con el perfil sistémico de cada sujeto. El mensaje del proyecto es que **mirar solo el cerebro no basta**: el cambio estructural debe interpretarse junto con el estado del cuerpo.

## Análisis vigente — `scripts/parte2_pls_en_desarrollo/pls_farahani_por_grupo.py`

Adaptado del código publicado con Farahani et al. (2026), `code12_HCPA_PLS.py`, que usa `pyls.behavioral_pls` (netneurolab).

| | Decisión |
|---|---|
| **Modelo** | Un PLS **por grupo**: Sano_Estable (n = 17; 13 M, 4 H) y Conversor (n = 12; 5 M, 7 H). Farahani hacía un PLS por sexo; aquí el bucle es por grupo |
| **X (cerebro)** | `Log_J_mediano`, `Pct_Atrofia_J085`. `J_hipocampo_mediano` se excluye: mediana(log J) = log(mediana J), es la misma variable |
| **Y (cuerpo)** | Edad, BMI, MAP, APOE4_carrier, Hipertensión, Diabetes (`dataset_PLS_maestro.csv`) |
| **Sexo** | Los scores de cada grupo se comparan entre mujeres y hombres (Mann–Whitney). Un PLS por grupo × sexo no es viable (subgrupo mínimo: 4) |
| **Inferencia** | 1000 permutaciones de sujetos (los "spins" de Farahani) y 1000 bootstraps; IC 95 % de las cargas Y; cargas X con IC desde el PLS invertido `behavioral_pls(Y, X)`, como en Farahani |

Cambios respecto al código original:
- bucle por grupo en vez de por sexo;
- sin mapas cerebrales ni parcelaciones;
- bootstrap con remuestreos que descartan los que dejan una columna constante;
- barras de error con el IC real (asimétrico);
- `np.row_stack = np.vstack` por compatibilidad con NumPy ≥ 2.4;
- `permindices=True` para la versión actual de pyls.

Salidas en `results/parte2_pls_en_desarrollo/pls_por_grupo/<grupo>/`:
- `varianza_explicada.png`
- `LV{1,2}_scores_por_sexo.png`
- `LV{1,2}_cargas_cuerpo.png` y `LV{1,2}_cargas_cerebro.png`
- `resumen.md` (en la carpeta superior)
- Excel con scores por sujeto: queda local y no se versiona.

### Resultados

| Grupo | LV1: % var · p perm | Cargas estables (IC 95 % no cruza 0) | Scores mujer vs hombre (p) |
|---|---|---|---|
| Sanos | 96.8 % · 0.108 | Log-J +0.56, % atrofia −0.70 ↔ **Edad +0.44** | cerebro 0.96 · cuerpo 0.48 |
| Conversores | 79.1 % · 0.168 | Log-J +0.68 ↔ **MAP −0.40** | cerebro 0.53 · cuerpo 1.00 |

- **Conversores:** más presión arterial media se asocia con más contracción cerebral.
- **Sanos:** el efecto de la edad refleja el tiempo de seguimiento, porque los mayores tuvieron seguimientos más cortos (ρ = −0.50, p = 0.042).
- **Significancia:** ninguna LV es significativa, y los scores no difieren entre sexos con este N.

## Análisis de referencia — `pls_todos_los_sujetos/`

PLS con los 29 sujetos juntos (X = 3 biomarcadores Jacobianos, implementación propia en NumPy). LV1: 83 % de covarianza, p = 0.255; MAP es la única carga estable (+0.38). Se conserva como referencia.

## Diseño descartado — `exploratorio_previo/`

Primer diseño con la base completa de OASIS-3 y subgrupos CN/MCI × sexo (X = sistémicas, Y = Hippo_norm y Centiloid). Se descartó porque esos grupos no corresponden a la clasificación del proyecto (sanos estables vs conversores).

## Trabajo futuro

- Ampliar la muestra para un PLS por grupo y por sexo.
- Más variables sistémicas (análisis de sangre, como en Farahani).
- Biomarcadores Jacobianos regionales y anualizados.
- Variables sistémicas longitudinales.
