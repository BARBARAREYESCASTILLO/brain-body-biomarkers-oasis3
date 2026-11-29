# Rutas que esperan los scripts

Los scripts usan rutas absolutas bajo `C:\Barbara_Reyes`. Para reproducir, recrear esta estructura o editar las constantes `BASE`, `DIR_JAC`, etc. al inicio de cada script.

```
C:\Barbara_Reyes\
├── jacobianos\                         <ID>_<Grupo>_Jacobiano.nii.gz (29 archivos)
├── Magíster_proce\
│   ├── sub-OASxxxxx\ses-dXXXX\anat\*_T1w.nii.gz
│   ├── cohort_20v20_procesado.csv      salida de la corrida exitosa del lote
│   ├── OASIS3_data_files\scans\...     tablas OASIS-3 (UDSb4, FreeSurfer, etc.)
│   └── figuras_reporte\
├── OASIS3_data_files\scans\            tablas OASIS-3 (Parte II)
├── OASIS3_demographics.csv
├── cohort_20v20.csv                    40 sujetos seleccionados
├── cruce_pdim_sexo_29sujetos.csv       sexo de los 29 sujetos
├── datos_jacobianos_reales.csv         biomarcadores de los 29 sujetos
└── qc_jacobianos_20v20.csv
```

| Script | Constantes de ruta |
|---|---|
| `scripts/parte1_jacobianos/*.py` | `BASE`, `DIR_JAC`, `DIR_SUJETOS`, `directorio_jacobianos` |
| `scripts/parte2_pls_en_desarrollo/build_dataset_PLS_maestro.py` | `BASE`, `OUT` |
| `scripts/parte2_pls_en_desarrollo/run_*.py` | Leen CSV del directorio de trabajo |

Nota: ITK no abre rutas absolutas con caracteres no ASCII (`Magíster`). `mapa_longitudinal.py` lo resuelve con `leer_ants()`, que cambia de directorio y lee con ruta relativa.
