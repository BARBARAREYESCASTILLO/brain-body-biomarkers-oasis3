# Parte II – Trabajo en desarrollo

> 🚧 **Esta parte NO está terminada.** Los scripts son experimentos exploratorios. Las figuras de `results/parte2_pls_en_desarrollo/` son **preliminares** y no deben presentarse como resultados definitivos.

## Objetivo

Estudiar la covariación entre factores sistémicos (cuerpo) y biomarcadores cerebrales mediante Partial Least Squares, inspirado en Farahani et al. (2026), *Aging and metabolism contribute separately to brain-body health*, PLoS Biology.

## Diseño PLS actual (acordado con el profesor)

| Caso | X (sistémicas) | Y (cerebrales) |
|---|---|---|
| **Caso 1** | BMI, MAP, APOE4_carrier | Hippo_norm, Centiloid |
| **Caso 2** | BMI, MAP, APOE4_carrier, Hypertension, Diabetes | Hippo_norm, Centiloid |

- Subgrupos: **CN-Female, CN-Male, MCI-Female, MCI-Male**.
- **Dementia excluido** por bajo tamaño muestral.
- Script: [`scripts/parte2_pls_en_desarrollo/run_PLS_sistemico_cerebral.py`](../scripts/parte2_pls_en_desarrollo/run_PLS_sistemico_cerebral.py).

## Construcción del dataset — `build_dataset_PLS_maestro.py`

| Variable | Fuente OASIS-3 | Definición en el código |
|---|---|---|
| Ancla temporal | FreeSurfer (primera sesión no `quarantined` con hipocampo e ICV) | Si no hay FS: primera visita CDR |
| Hippo_norm | FreeSurfer | `TOTAL_HIPPOCAMPUS_VOLUME / IntraCranialVol` |
| Centiloid | PET amiloide (`Centiloid_fSUVR_rsf_TOT_CORTMEAN`) | Visita más cercana al ancla |
| BMI | UDSb1 (peso en lb, talla en in) | kg / m², peso y talla de la misma visita |
| MAP | UDSb1 | PAD + (PAS − PAD)/3, PAS y PAD de la misma visita |
| Hypertension, Diabetes | UDSa5 | 1 = activo o remoto, 0 = ausente, 9 → NaN |
| APOE4_carrier | Demografía (APOE) | 1 si el genotipo contiene un alelo 4 |
| CDRTOT, MMSE | UDSb4 | Visita más cercana al ancla |
| Age | Demografía | `AgeatEntry + Anchor_day / 365.25` |

- Cada variable se toma de la visita **más cercana al ancla**, y se guarda la distancia en días (`Gap_days_*`). **TODO: no hay ventana máxima**, así que la distancia puede ser de años.
- Sin imputación; los PLS usan casos completos (complete-case).
- TODO: la columna **`Grupo_Cognitivo`** (CN / MCI / Dementia), que usan todos los PLS, **no la crea este script**. Se agregó a `dataset_PLS_principal.csv` el 20-10-2026 con un script que no está en el proyecto. Documentar el criterio (presumiblemente CDRTOT = 0 / 0.5 / ≥ 1).

## Método común

- `pyls.behavioral_pls` (pyls 0.1.6), **1000 permutaciones, 1000 bootstraps, seed = 0**.
- z-score solo de las variables continuas; las binarias (APOE4_carrier, Hypertension, Diabetes) sin escalar.
- Bootstraps con reemplazo; se descartan los remuestreos que dejan una columna constante.
- Loadings = correlación de cada variable con el score del bloque opuesto. IC 95 % por percentiles con rotación de Procrustes hacia la solución original.
- Signo de LV1 fijado para que el loading de Centiloid sea positivo.
- En las figuras PLS: rojo = IC no cruza 0 (estable); gris = IC cruza 0. Este rojo **no** es el "rojo = contracción" de las figuras de Jacobianos.

## Experimentos exploratorios incluidos

| Fecha | Script | X | Y | Grupos | Figuras |
|---|---|---|---|---|---|
| 21-10 11:17 | `run_PLS_ModeloC.py` | Age, Centiloid, Hippo_norm | CDRTOT, MMSE | Todos juntos | `PLS_OASIS_LV1_loadings.svg` |
| 21-10 11:33 | `analisis_LV1_grupos.py` | — (usa scores del Modelo C) | — | CN / MCI / Dementia | `LV1_*score_{Boxplot,Violinplot}.png` + ANOVA, Kruskal-Wallis, Tukey, Dunn |
| 21-10 12:16 | `run_PLS_grupos_sexo_2x2.py` | ⚠️ "Caso 1": Age, BMI, MAP, APOE4, Centiloid, Hippo_norm · "Caso 2": + HTA, DM | CDRTOT, MMSE (solo MMSE si CDR es constante) | CN/MCI × sexo | `PLS_Loadings_CN_MCI_Sex_Caso{1,2}.png` |
| 21-10 12:52 | **`run_PLS_sistemico_cerebral.py`** | **Diseño actual** (tabla de arriba) | Hippo_norm, Centiloid | CN/MCI × sexo | `PLS_Caso{1,2}_CN_MCI_4panel.png` |

⚠️ `run_PLS_grupos_sexo_2x2.py` usa los nombres "Caso 1/Caso 2" para un diseño **distinto** del actual: X incluye edad y las variables cerebrales, e Y es clínico. No confundir.

Experimentos previos **no incluidos** (están en el proyecto original): `run_PLS_principal.py`, `run_PLS_sex.py`, `run_PLS_grupos_sexo.py`. También existe un análisis aparte, `analisis_PLS_farahani/scripts/pls_analisis.py`, con X = 43 métricas FreeSurfer, Y = 11 variables corporales, e incluye Dementia. TODO: decidir si se integra.

## Resultados

**TODO.** No se reportan resultados en esta etapa. Las figuras exploratorias están en `results/parte2_pls_en_desarrollo/figuras/` como registro del trabajo, no como hallazgos.

## PENDIENTE

- [ ] **Validación final de biomarcadores**: ventana temporal máxima entre ancla y cada variable; criterio de `Grupo_Cognitivo`; N por subgrupo.
- [ ] **Integración definitiva Brain-Body**: elegir el diseño final (Caso 1 / Caso 2 / X cerebral ampliado) y su justificación.
- [ ] **Análisis con Jacobianos dentro del PLS**: incorporar `J_hipocampo_mediano`, `Log_J_mediano` y `Pct_Atrofia_J085`. Requiere resolver la máscara de hipocampo (Parte I) y que el N con Jacobiano (29) alcance para el PLS.
- [ ] **Optimización de variables cerebrales**: grosor cortical, volúmenes regionales, mielina, FA/MD, fMRI.
- [ ] Centralizar rutas y fijar el orden de ejecución.
