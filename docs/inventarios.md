# Inventarios

## 1. Datasets (no incluidos en el repositorio)

| Dataset | Origen | Parte | Uso | N |
|---|---|---|---|---|
| T1w longitudinales | OASIS-3 MR sessions (`sub-*/ses-*/anat/*_T1w.nii.gz`) | I | Registro SyN | 40 seleccionados → 29 |
| `tabla_sujetos_waves_CDR_MMSE.csv` | Derivado de OASIS-3 clínico | I | Selección 20 + 20 | TODO |
| `cohort_20v20.csv` | Derivado | I | Sesiones basal / seguimiento | 40 |
| `cohort_20v20_procesado.csv` | Salida del lote | I | Estado del procesamiento | 29 |
| `jacobianos/*_Jacobiano.nii.gz` | Salida del lote | I | Mapas J | 29 |
| `qc_jacobianos_20v20.csv` | `calibracion.py` | I | QC | 29 |
| `datos_jacobianos_reales.csv` | `log_jacobiano.py` (versión anterior) | I | Biomarcadores | 29 |
| `cruce_pdim_sexo_29sujetos.csv` | TODO: script no encontrado | I | Sexo de los 29 | 29 |
| `OASIS3_demographics.csv` | OASIS-3 | I, II | Sexo, edad, APOE | — |
| FreeSurfer (`FS-Freesurfer_output`) | OASIS-3 | II | Hipocampo, ICV | TODO |
| UDSb1 / UDSb4 / UDSa5 | OASIS-3 clínico | II | BMI, PA, CDR, MMSE, HTA, DM | TODO |
| Centiloid | OASIS-3 PET | II | Amiloide | TODO |
| `dataset_PLS_maestro.csv` | `build_dataset_PLS_maestro.py` | II | Base de los PLS | TODO (ver `reporte_PLS_datasets.txt`) |
| `dataset_PLS_principal.csv` | idem + `Grupo_Cognitivo` (script no encontrado) | II | Entrada de los PLS | TODO por subgrupo |

## 2. Biomarcadores

| Biomarcador | Parte | Definición | Estado |
|---|---|---|---|
| `J_hipocampo_mediano` | I · II (X) | Mediana de J en Ω = {J > 0.1} | ✅ calculado · ⚠️ sin máscara de hipocampo |
| `Log_J_mediano` | I · II (X) | Mediana de log J en Ω | ✅ calculado |
| `Pct_Atrofia_J085` | I · II (X) | % de Ω con J ≤ 0.85 | ✅ calculado |
| `Age` | II (Y) | Edad al ancla temporal | 🚧 |
| `BMI` | II (Y) | kg / m² | 🚧 |
| `MAP` | II (Y) | PAD + (PAS − PAD)/3 | 🚧 |
| `APOE4_carrier` | II (Y) | ≥ 1 alelo ε4 | 🚧 |
| `Hypertension`, `Diabetes` | II (Y) | Antecedente activo o remoto | 🚧 |
| `Hippo_norm`, `Centiloid` | Diseño previo (archivado) | Volumen hipocampal / ICV · amiloide | No se usan en el diseño vigente |

## 3. Figuras

### Parte I (`results/parte1_jacobianos/figuras/`)

Convención de colores: **rojo = contracción, azul = expansión**. Ninguna figura muestra IDs ni datos clínicos por sujeto.

| Figura | Script | Fig. en la 1ª entrega |
|---|---|---|
| `figura_comparativa_jacobiano_20v20.png` | `mapa.py` | 1 |
| ~~`casos_representativos_2x2.png`~~ | **Eliminada**: sin script de origen, mostraba IDs y `Pct_Atrofia_J085` por sujeto, colores invertidos | 2A |
| ~~`casos_representativos_hipocampo_2x2.png`~~ | **Eliminada**: mismos motivos | 2B |
| `mapa_2x2_sexo_grupo.png` | `mapa_imagen_2x2.py` | 3 (TODO: confirmar) |
| `poster_jacobiano_2x2.png` | `mapa_repr_2x2.py` | 3 (TODO: confirmar) |
| `poster_progresion_demencia.png` | `mapa_longitudinal.py` | 4A |
| `poster_envejecimiento_normal.png` | `mapa_longitudinal.py` | 4B |
| `violinplot_jacobianos.png` | `log_jacobiano.py` | — |

No incluidas, por origen no verificado: `comparacion_3_metodos_partial_corr.png`, `comparacion_de_métodos.png`, `comparacion_sanos_vs_conversores.png`, `boxplots_comparación.png` (carpeta `figuras_reporte/` de la raíz del proyecto original).

### Parte II (`results/parte2_pls_en_desarrollo/pls_por_grupo/<grupo>/`)

| Figura | Script |
|---|---|
| `varianza_explicada.png` | `pls_farahani_por_grupo.py` |
| `LV{1,2}_scores_por_sexo.png` (scores cerebro vs cuerpo por sexo + comparación mujer/hombre) | `pls_farahani_por_grupo.py` |
| `LV{1,2}_cargas_cuerpo.png`, `LV{1,2}_cargas_cerebro.png` (IC 95 %; rojo = estable) | `pls_farahani_por_grupo.py` |
| `../resumen.md` (LV, cargas, scores por sexo) | `pls_farahani_por_grupo.py` |

Referencia (PLS con todos los sujetos juntos): `results/parte2_pls_en_desarrollo/pls_todos_los_sujetos/`, script `pls_todos_los_sujetos/pls_cohorte_jacobianos.py`.

Diseño previo **descartado** (subgrupos CN/MCI): figuras en `results/parte2_pls_en_desarrollo/exploratorio_previo/figuras/`, scripts en `scripts/parte2_pls_en_desarrollo/exploratorio_previo/`.
