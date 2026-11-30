# Parte II – Trabajo en desarrollo

> 🚧 **Esta parte NO está terminada.** Los resultados son **preliminares** y no deben presentarse como definitivos.

## Objetivo

Estudiar la covariación entre los biomarcadores Jacobianos de la Parte I (cerebro) y factores sistémicos (cuerpo) en la **misma cohorte longitudinal**, mediante Partial Least Squares, inspirado en Farahani et al. (2026), *Aging and metabolism contribute separately to brain-body health*, PLoS Biology.

## Cohorte y grupos

Los grupos son los de la Parte I. **No se usa la clasificación CN / MCI / Dementia.**

| Grupo | Definición | N con Jacobiano |
|---|---|---|
| **Sano_Estable** | CDR = 0 en todas las visitas | 17 |
| **Conversor** (`Progresion_CDR3` en los archivos) | CDR = 0 al inicio y distinto de 0 en el seguimiento. Por el criterio de selección (CDR final ≥ 1), los 12 de esta cohorte llegan a CDR 3 | 12 |

- N = **29**: los 40 sujetos seleccionados, menos 11 sin Jacobiano.
- 18 mujeres y 11 hombres. **Sin estratificar por sexo** (Sano_Estable: 13 mujeres / 4 hombres).
- Los grupos no entran al PLS; se usan solo para marcar los puntos en el gráfico de scores.

## Diseño PLS — `scripts/parte2_pls_en_desarrollo/pls_cohorte_jacobianos.py`

Orientación como Farahani: **X = cerebro, Y = cuerpo**.

| Bloque | Variables | Fuente |
|---|---|---|
| **X (cerebro)** | `J_hipocampo_mediano`, `Log_J_mediano`, `Pct_Atrofia_J085` | Parte I (`datos_jacobianos_reales.csv`) |
| **Y (cuerpo)** | Edad, BMI, MAP, APOE4_carrier, Hipertensión, Diabetes | `dataset_PLS_maestro.csv` (`build_dataset_PLS_maestro.py`) |

Método (implementación propia en NumPy, sin pyls):
- z-score de todas las variables → R = Xᵀ·Y / (n − 1) → SVD.
- Signo de cada LV: la carga Y de mayor magnitud queda positiva.
- **1000 permutaciones** (filas de X) → p de cada LV.
- **1000 bootstraps** con alineación de Procrustes → IC 95 % de los loadings Y y BSR de los pesos X (estable si |BSR| > 2.58).
- **Validación cruzada** 80/20 × 100 particiones, con su propia permutación (100).
- Fundamento matemático: [`docs/matematicas.md`](matematicas.md).

Nota: `J_hipocampo_mediano` y `Log_J_mediano` contienen la misma información (mediana(log J) = log(mediana J)). Por eso tienen cargas idénticas y la LV3 explica ~0 % de la covarianza.

### Variables del cuerpo (`build_dataset_PLS_maestro.py`)

| Variable | Fuente OASIS-3 | Definición |
|---|---|---|
| Age | Demografía | `AgeatEntry + Anchor_day / 365.25` |
| BMI | UDSb1 (lb, in) | kg / m², peso y talla de la misma visita |
| MAP | UDSb1 | PAD + (PAS − PAD)/3, de la misma visita |
| APOE4_carrier | Demografía (APOE) | 1 si el genotipo tiene un alelo 4 |
| Hypertension, Diabetes | UDSa5 | 1 = activo o remoto, 0 = ausente, 9 → NaN |

- Cada variable se toma de la visita más cercana al **ancla** (primera sesión FreeSurfer válida).
- ⚠️ TODO: el ancla no es la sesión basal del Jacobiano, y no hay ventana temporal máxima.

## Resultados preliminares

Salidas en `results/parte2_pls_en_desarrollo/cohorte_jacobianos/`: `LV{1,2,3}_scores.png`, `LV{1,2,3}_cargas.png` y `resumen.md` (tabla completa).

| LV | % cov | p perm | r scores | r CV (p) |
|---|---|---|---|---|
| LV1 | 83.0 | 0.255 | 0.51 | 0.26 (0.119) |
| LV2 | 17.0 | 0.219 | 0.39 | −0.05 (0.644) |
| LV3 | 0.0 | 0.197 | 0.34 | −0.29 (0.960) |

Ninguna LV es significativa. En LV1, la única carga estable es MAP (+0.38), frente a J y log J medianos (−0.53).

## Diseño previo descartado (archivado)

El primer diseño de la Parte II usaba la base completa de OASIS-3 (no la cohorte), con subgrupos **CN / MCI × sexo** y X = sistémicas, Y = Hippo_norm y Centiloid ("Casos 1 y 2"). Se descartó porque esos grupos no corresponden a la clasificación del proyecto (sanos estables vs conversores).

Sus scripts y figuras se conservan como registro, sin usarse:
- `scripts/parte2_pls_en_desarrollo/exploratorio_previo/`: `run_PLS_sistemico_cerebral.py`, `run_PLS_grupos_sexo_2x2.py`, `run_PLS_ModeloC.py`, `analisis_LV1_grupos.py`
- `results/parte2_pls_en_desarrollo/exploratorio_previo/figuras/`

## PENDIENTE

- [ ] **Validación final de biomarcadores**: máscara cerebral para los Jacobianos (hoy incluyen fondo) y alinear el ancla temporal de las variables del cuerpo con la sesión basal.
- [ ] **Integración definitiva Brain-Body**: decidir si se mantiene `J_hipocampo_mediano` y `Log_J_mediano` juntos (redundantes).
- [ ] **Optimización de variables cerebrales**: TODO.
