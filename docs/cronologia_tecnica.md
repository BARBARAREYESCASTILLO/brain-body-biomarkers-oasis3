# Cronología técnica

Fechas reconstruidas desde las fechas de modificación de los archivos del proyecto (respaldo de Google Drive) y desde la primera entrega. Son la **última modificación** de cada archivo, no necesariamente su creación.

## Parte I – Jacobianos (completada)

| Fecha (2026) | Hito | Evidencia |
|---|---|---|
| 02-10 | Revisión de código de referencia (tendencias a lo largo de la vida, HCP / OASIS) | `oasis_lifespan_trends.py`, `code0/hcp_lifespan_trends.py` (no incluidos: código de referencia) |
| 05-10 | Exploración de OAS30001 y **prototipo SyN + Jacobiano** | `notebooks/01_prototipo_syn_jacobiano_OAS30001.ipynb` |
| 07-10 | **Selección 20 + 20** por CDR y MMSE | `notebooks/00_seleccion_cohorte_mejores_peores.ipynb`, `mejores_20.csv`, `peores_20.csv` |
| 08-10 | Gráficos exploratorios de biomarcadores | `plot_biomarkers.py` (no incluido) |
| 10-10 19:55 | Cohorte con sesiones basal y de seguimiento | `cohort_20v20.csv` |
| 10-10 20:16 / 20:54 | Entornos `.venv` (Python 3.14) y `.venv_ants` (Python 3.12, ANTsPy) | `pyvenv.cfg` |
| 10-10 21:34 | 1ª corrida del lote: **falla** (40/40 sin archivos) | `cohort_20v20_procesado.csv` (raíz) |
| 10-10 ~22:36–23:13 | **2ª corrida: 29 Jacobianos** (~1.3 min/sujeto) | `jacobianos/*.nii.gz`, `Magíster_proce/cohort_20v20_procesado.csv` |
| 10-10 23:21 | **QC** de Jacobianos | `calibracion.py` → `qc_jacobianos_20v20.csv` |
| 10-10 23:23 | Primera figura: mapas J puros | `mapa.py` |
| 10-10 23:46 | Respaldo | `respaldo_10_10_2026/` |
| 11-10 15:45 | Figuras de reporte | `figuras_reporte/` |
| 11-10 16:00 | **Biomarcadores** de los 29 sujetos | `datos_jacobianos_reales.csv` |
| 11-10 16:16–17:10 | log J, diagnóstico de geometría, mapas 2x2 | `log_jacobiano.py`, `diagnostico_jacobianos.py`, `mapa_imagen_2x2.py`, `mapa_repr_2x2.py` |
| 12-10 | Inventario de variables OASIS-3 cruzables con los Jacobianos | `inventario_biomarcadores.py` |
| 14-10 | **Figura longitudinal** CDR 0→3 / CDR 0→0 por sexo | `mapa_longitudinal.py` |
| **15-10** | **Primera entrega** (Parte I) | `Primer_avance_Barbara_Reyes.docx` (fuera del repositorio: sus figuras muestran IDs de sujetos) |

## Parte II – PLS (en desarrollo)

| Fecha (2026) | Hito | Evidencia |
|---|---|---|
| 15-10 | Primer archivo PLS | `PLS` (raíz) |
| 19-10 21:37 | Revisión de código de referencia PLS | `code12_HCPA_PLS.py` (no incluido) |
| 19-10 21:49 | **Dataset maestro PLS** y reportes de cobertura | `build_dataset_PLS_maestro.py` |
| 19-10 22:32–22:37 | PLS principal y por sexo | `run_PLS_principal.py`, `run_PLS_sex.py` (no incluidos) |
| 20-10 17:34 | Se agrega `Grupo_Cognitivo` | `dataset_PLS_principal.csv`, `resumen_grupos_cognitivos.csv` (TODO: script no encontrado) |
| 21-10 11:13 | Análisis de casos completos y NA | `N_complete_case_modelos_PLS.csv`, `NA_por_variable_PLS.csv` |
| 21-10 11:17 | PLS Modelo C (exploratorio) | `exploratorio_previo/run_PLS_ModeloC.py` |
| 21-10 11:33 | Scores de LV1 por grupo | `exploratorio_previo/analisis_LV1_grupos.py` |
| 21-10 11:39–12:16 | PLS por grupo × sexo | `run_PLS_grupos_sexo.py` (no incluido), `exploratorio_previo/run_PLS_grupos_sexo_2x2.py` |
| 21-10 12:52 | Casos 1 y 2 con subgrupos CN/MCI × sexo (**descartado después**) | `exploratorio_previo/run_PLS_sistemico_cerebral.py` |
| 29-11 | PLS con los 29 sujetos juntos (referencia), X = 3 biomarcadores Jacobianos, Y = cuerpo | `pls_todos_los_sujetos/pls_cohorte_jacobianos.py` |
| 30-11 | **Análisis final**: PLS por grupo adaptado del código de Farahani, scores por sexo | `pls_farahani_por_grupo.py` |
| 30-11 | Informe final (LaTeX) | `informe/main.pdf` |
