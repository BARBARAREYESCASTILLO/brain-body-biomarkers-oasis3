# brain-body-biomarkers-oasis3

**Integración de Biomarcadores Estructurales y Derivados de Determinantes Jacobianos para el Estudio Longitudinal del Envejecimiento Cerebral**

Bárbara Paulina Reyes Castillo · Ingeniería Civil Biomédica, Universidad de Valparaíso · BME423 – Procesamiento Digital de Imágenes Médicas

📄 **Informe:** [`informe/main.pdf`](informe/main.pdf) · Presentación: presencial

---

## Descripción

El proyecto evalúa si biomarcadores derivados del **registro deformable longitudinal** de resonancias T1 (OASIS-3) cuantifican el cambio estructural cerebral en una cohorte de **sanos estables** (CDR 0 en todas las visitas) y **conversores** (CDR 0 al inicio que sube a ≠ 0).

| Parte | Contenido | Estado |
|---|---|---|
| **I** | Cohorte 40 → 29 sujetos · registro SyN (ANTsPy) · determinante Jacobiano · 3 biomarcadores (`J_hipocampo_mediano`, `Log_J_mediano`, `Pct_Atrofia_J085`) · QC · figuras longitudinales | ✅ Completada |
| **II** | PLS cerebro–cuerpo: X = 3 biomarcadores Jacobianos, Y = edad, BMI, MAP, APOE4, hipertensión, diabetes (N = 29) | 🚧 En desarrollo (resultados preliminares) |

**Resultados principales:** los 29 Jacobianos pasan el QC (0 inversiones). Los biomarcadores globales no separan los grupos (p ≥ 0.34), mientras que el volumen hipocampal de FreeSurfer sí lo hace (p < 0.001). `Pct_Atrofia_J085` aumenta con los años de seguimiento (ρ = 0.50, p = 0.006). El PLS no muestra covariación significativa (LV1 p = 0.26). Detalle y discusión en el informe.

Convención de colores en las figuras de Jacobianos: 🔴 rojo = contracción · 🔵 azul = expansión.

## Requisitos

- Python **3.12** para la Parte I (ANTsPy no publica paquetes para 3.14) y Python **3.12–3.14** para la Parte II.
- Windows, Linux o macOS. El registro de un sujeto tarda ~1.3 min en un computador personal.
- Para compilar el informe: [Tectonic](https://tectonic-typesetting.github.io) o cualquier distribución LaTeX (también Overleaf).

## Instalación

```bash
git clone https://github.com/BARBARAREYESCASTILLO/brain-body-biomarkers-oasis3.git
cd brain-body-biomarkers-oasis3

# Parte I
python -m venv .venv_ants
.venv_ants\Scripts\activate          # Linux/macOS: source .venv_ants/bin/activate
pip install -r requirements-parte1.txt

# Parte II
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements-parte2.txt
```

## Datos (no incluidos)

El repositorio **no contiene datos**: OASIS-3 exige un acuerdo de uso y no permite redistribuirlos.

1. Solicitar acceso en https://www.oasis-brains.org y aceptar el *Data Use Agreement*.
2. Descargar las sesiones T1w de los sujetos de la cohorte y las tablas clínicas (UDSb4: CDR/MMSE; UDSb1; UDSa5; demografía; FreeSurfer; Centiloid). Los scripts oficiales de descarga están en https://github.com/NrgXnat/oasis-scripts.
3. Ubicar los archivos según [`config/rutas_esperadas.md`](config/rutas_esperadas.md) y ajustar la constante `BASE` de cada script.

## Ejecución y reproducción

**Parte I** (`scripts/parte1_jacobianos/`):

| Paso | Comando / archivo | Salida |
|---|---|---|
| 1. Selección de la cohorte | `notebooks/00_seleccion_cohorte_mejores_peores.ipynb` | 20 sanos + 20 conversores |
| 2. Registro SyN y Jacobiano | `notebooks/01_prototipo_syn_jacobiano_OAS30001.ipynb` (un sujeto) | `<ID>_<Grupo>_Jacobiano.nii.gz` |
| 3. Control de calidad | `python calibracion.py` · `python diagnostico_jacobianos.py` | `qc_jacobianos_20v20.csv` |
| 4. Biomarcadores | `python log_jacobiano.py` | `results/parte1_jacobianos/figuras/violinplot_jacobianos.png` |
| 5. Estadística | `python estadistica_biomarcadores.py` | `results/parte1_jacobianos/estadistica_biomarcadores.md` |
| 6. Figuras | `python mapa.py`, `mapa_imagen_2x2.py`, `mapa_repr_2x2.py`, `mapa_longitudinal.py` | `results/parte1_jacobianos/figuras/` |

**Parte II** (`scripts/parte2_pls_en_desarrollo/`):

| Paso | Comando | Salida |
|---|---|---|
| 1. Variables sistémicas | `python build_dataset_PLS_maestro.py` | `dataset_PLS_maestro.csv` (local, no versionado) |
| 2. PLS + scores | `python pls_cohorte_jacobianos.py` | `results/parte2_pls_en_desarrollo/cohorte_jacobianos/` |

Los resultados de los pasos 5 (Parte I) y 2 (Parte II) se pueden reproducir directamente con los CSV de entrada. El paso 2 de la Parte I está implementado para un sujeto: el script por lotes original no se conservó (ver *Limitaciones* en el informe).

**Informe:**
```bash
cd informe
tectonic -X compile main.tex        # genera main.pdf
```

## Estructura

```
├── README.md
├── requirements-parte1.txt / requirements-parte2.txt
├── config/rutas_esperadas.md          rutas de datos que esperan los scripts
├── notebooks/                         selección de cohorte y prototipo SyN
├── scripts/
│   ├── parte1_jacobianos/             QC, biomarcadores, estadística, figuras
│   └── parte2_pls_en_desarrollo/      variables sistémicas y PLS (exploratorio_previo/: diseño descartado)
├── results/                           figuras y tablas agregadas (sin datos por sujeto)
├── docs/                              pipeline, matemáticas, cronología, inventarios, guía de defensa
└── informe/                           LaTeX (main.tex, secciones/, referencias.bib) y main.pdf
```

## Privacidad

Ninguna figura muestra identificadores ni datos clínicos por sujeto. Algunos scripts contienen IDs OASIS de los sujetos usados en las figuras, por eso el repositorio es **privado** y se comparte solo con el equipo docente.

## Referencias principales

LaMontagne et al. (2019) OASIS-3 · Avants et al. (2008) SyN · Tustison et al. (2010) N4 · Hua et al. (2008) TBM · Krishnan et al. (2011) PLS · Farahani et al. (2026). Lista completa en [`informe/referencias.bib`](informe/referencias.bib).
