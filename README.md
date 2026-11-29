# brain-body-biomarkers-oasis3

**Integración de Biomarcadores Estructurales, Cognitivos y Derivados de Determinantes Jacobianos para el Estudio Longitudinal del Envejecimiento Cerebral**

Procesamiento de imágenes T1 de OASIS-3 para evaluar atrofia cerebral en sujetos sanos y con deterioro cognitivo.

Autora: Bárbara Paulina Reyes Castillo · Magíster · Procesamiento Digital de Imágenes Médicas

---

## Estado del proyecto

| Parte | Contenido | Estado |
|---|---|---|
| **Parte I** | Procesamiento longitudinal de T1: cohorte, registro SyN, Jacobianos, biomarcadores, figuras | ✅ **Completada** (con pendientes de trazabilidad, ver abajo) |
| **Parte II** | Análisis Brain-Body mediante PLS | 🚧 **Trabajo en desarrollo**: experimentos exploratorios, sin resultados definitivos |

La Parte II **no está terminada**. Sus scripts y figuras son exploratorios y no deben citarse como resultados finales.

---

## Parte I – Jacobianos longitudinales (completada)

```
T1 basal + T1 seguimiento
   → [N4: declarado en la primera entrega, sin código que lo respalde]
   → Registro SyN (ANTsPy; fixed = basal, moving = seguimiento)
   → Campo de deformación (fwdtransforms[0])
   → Determinante Jacobiano J(x)
   → log J(x)
   → Biomarcadores: J_hipocampo_mediano, Log_J_mediano, Pct_Atrofia_J085
   → Figuras (mapas, casos representativos, longitudinales)
```

- **Cohorte:** 40 sujetos seleccionados (20 Sano_Estable + 20 Progresion_CDR3) → **29 procesados con éxito (17 Sano_Estable, 12 Progresion_CDR3)**.
- **Convención de colores en las figuras de Jacobianos:** 🔴 rojo = contracción · 🔵 azul = expansión.
- Detalle completo y verificado: [`docs/parte1/pipeline_jacobianos.md`](docs/parte1/pipeline_jacobianos.md).

**Pendientes de trazabilidad (Parte I):**
- TODO: el script por lotes ("script del Día 2") que generó los 29 Jacobianos no está en el respaldo del proyecto. Solo existe el prototipo de un sujeto ([`notebooks/01_prototipo_syn_jacobiano_OAS30001.ipynb`](notebooks/01_prototipo_syn_jacobiano_OAS30001.ipynb)).
- TODO: no hay código que confirme la corrección N4.
- TODO: `J_hipocampo_mediano` se calcula sobre todo el volumen con J > 0.1, **sin máscara de hipocampo**. Renombrar o recalcular con máscara.

## Parte II – Trabajo en desarrollo

Análisis Brain-Body con PLS conductual (`pyls.behavioral_pls`), inspirado en Farahani et al. (2026).

| Caso | X (sistémicas) | Y (cerebrales) |
|---|---|---|
| Caso 1 | BMI, MAP, APOE4_carrier | Hippo_norm, Centiloid |
| Caso 2 | BMI, MAP, APOE4_carrier, Hypertension, Diabetes | Hippo_norm, Centiloid |

Subgrupos: CN-Female, CN-Male, MCI-Female, MCI-Male. Dementia excluido por bajo tamaño muestral.

Detalle: [`docs/parte2_en_desarrollo.md`](docs/parte2_en_desarrollo.md).

**PENDIENTE:**
- [ ] Validación final de biomarcadores
- [ ] Integración definitiva Brain-Body
- [ ] Análisis con Jacobianos dentro del PLS
- [ ] Optimización de variables cerebrales

---

## Estructura del repositorio

```
brain-body-biomarkers-oasis3/
├── README.md
├── requirements-parte1.txt          # entorno .venv_ants (Python 3.12, ANTsPy)
├── requirements-parte2.txt          # entorno .venv (Python 3.14, pyls)
├── config/rutas_esperadas.md        # carpetas y archivos que esperan los scripts
├── scripts/
│   ├── parte1_jacobianos/           # QC, biomarcadores, figuras
│   └── parte2_pls_en_desarrollo/    # dataset y PLS exploratorios
├── notebooks/
│   ├── 00_seleccion_cohorte_mejores_peores.ipynb
│   └── 01_prototipo_syn_jacobiano_OAS30001.ipynb
├── results/
│   ├── parte1_jacobianos/figuras/
│   └── parte2_pls_en_desarrollo/figuras/   # PRELIMINARES
├── docs/
│   ├── parte1/pipeline_jacobianos.md
│   ├── parte2_en_desarrollo.md
│   ├── inventarios.md               # datasets, biomarcadores, figuras
│   ├── cronologia_tecnica.md
│   ├── matematicas.md
│   └── defensa_oral.md
└── informe/                         # LaTeX (main.tex + capítulos)
```

## Datos

Este repositorio **no contiene datos**: ni imágenes, ni Jacobianos, ni tablas por sujeto. OASIS-3 requiere un acuerdo de uso de datos y no permite redistribuirlos. Los datos se obtienen en https://www.oasis-brains.org y se ubican según [`config/rutas_esperadas.md`](config/rutas_esperadas.md).

Las figuras no muestran IDs ni datos clínicos por sujeto. Algunos scripts sí contienen IDs OASIS de los sujetos representativos (para seleccionarlos), por lo que el repositorio debe mantenerse **privado**.

## Reproducción

```bash
# Parte I (Python 3.12)
python -m venv .venv_ants && .venv_ants\Scripts\activate
pip install -r requirements-parte1.txt

# Parte II (Python 3.14)
python -m venv .venv && .venv\Scripts\activate
pip install -r requirements-parte2.txt
```

Los scripts usan rutas absolutas (`C:\Barbara_Reyes\...`). Ajustarlas según `config/rutas_esperadas.md`. TODO: centralizar las rutas en un archivo de configuración.

Orden de ejecución: [`docs/parte1/pipeline_jacobianos.md`](docs/parte1/pipeline_jacobianos.md) y [`docs/parte2_en_desarrollo.md`](docs/parte2_en_desarrollo.md).

## Referencias principales

- LaMontagne et al. (2019). OASIS-3. *medRxiv*. doi:10.1101/2019.12.13.19014902
- Maralani et al. (2017). Jacobian operator field. *AJNR* 38(11). doi:10.3174/ajnr.A5352
- Avants et al. (2008). SyN. *Medical Image Analysis* 12(1).
- Tustison et al. (2010). N4ITK. *IEEE TMI* 29(6).
- Farahani et al. (2026). *Aging and metabolism contribute separately to brain-body health.* PLoS Biology. TODO: completar volumen y doi.
- McIntosh & Lobaugh (2004). PLS for neuroimaging. *NeuroImage* 23.

Ver [`informe/referencias.bib`](informe/referencias.bib).
