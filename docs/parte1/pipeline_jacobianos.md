# Parte I – Pipeline de Jacobianos longitudinales (completada)

Cada afirmación indica su fuente: **[código]** = script del repositorio, **[archivo]** = metadatos o columnas de archivos del proyecto, **[entrega]** = primera entrega (15-10-2026). Lo que no se pudo verificar queda como **TODO**.

---

## 1. Construcción de la cohorte

### 1.1 Selección 20 + 20 — [código] `notebooks/00_seleccion_cohorte_mejores_peores.ipynb`

Entrada: `tabla_sujetos_waves_CDR_MMSE.csv` (CDR y MMSE por visita). Se resume cada sujeto y se aplican estos criterios:

| Grupo | Criterio | Orden | N |
|---|---|---|---|
| **Sano_Estable** ("mejores") | CDR mín = CDR máx = 0 **y** MMSE mín = 30 | MMSE promedio ↓, N visitas ↓ | primeros 20 |
| **Progresion_CDR3** ("peores") | MMSE inicial ≥ 29, MMSE final < 25, CDR inicial = 0, CDR final ≥ 1 | caída de MMSE ↓, aumento de CDR ↓, N visitas ↓ | primeros 20 |

Salidas: `mejores_20.csv` y `peores_20.csv` (07-10-2026).

TODO: el script que generó `tabla_sujetos_waves_CDR_MMSE.csv` no está en el proyecto.

### 1.2 Sesiones basal y de seguimiento — [archivo] `cohort_20v20.csv` (10-10-2026 19:55)

Columnas: `OASISID, Grupo, Sesion_Basal, Sesion_Seguimiento, Dias_Intervalo, CDR_Basal, CDR_Seguimiento, Ruta_NIfTI_Basal, Ruta_NIfTI_Seguimiento, Estado_Archivos`.

TODO: el script que eligió las sesiones de MR y armó este archivo no está en el proyecto.

### 1.3 Reducción a 29 sujetos — [archivo] `cohort_20v20_procesado.csv`

| Corrida | Archivo | Resultado |
|---|---|---|
| 1ª (10-10 21:34) | `cohort_20v20_procesado.csv` (raíz) | 40/40 `Omitido (Faltan archivos)`: rutas NIfTI no encontradas |
| 2ª (10-10, terminada 23:13) | `Magíster_proce/cohort_20v20_procesado.csv` | **29 `Procesado Exitosamente`** |

Cohorte final:

| Grupo | Seleccionados | Procesados | Perdidos | CDR basal → seguimiento | Intervalo (años) media [mín–máx] |
|---|---|---|---|---|---|
| Sano_Estable | 20 | **17** | 3 | 0 → 0 | 7.1 [2.8–15.2] |
| Progresion_CDR3 | 20 | **12** | 8 | 0 → 3 | 5.0 [1.3–12.0] |
| **Total** | 40 | **29** | 11 | | |

Tiempo de procesamiento por sujeto: 1.26 ± 0.12 min (1.02–1.42) [archivo: `Tiempo_Minutos`].

Motivos de pérdida [entrega]: imágenes faltantes, inconsistencias de carpetas o geometría, fallas del pipeline. TODO: motivo por sujeto (el CSV exitoso solo lista los 29 procesados).

⚠️ **Desbalance:** se perdió el 40 % de los progresores y el 15 % de los sanos.

---

## 2. Preprocesamiento y registro

### 2.1 Corrección N4

[entrega] Se declara aplicada sobre las imágenes basales y de seguimiento.
**TODO: no existe código en el proyecto que llame a `ants.n4_bias_field_correction`.** Confirmar con el script por lotes.

### 2.2 Registro SyN — [código] `notebooks/01_prototipo_syn_jacobiano_OAS30001.ipynb` (prototipo de un sujeto)

```python
registro = ants.registration(fixed=img_basal, moving=img_seguimiento, type_of_transform='SyN')
```

- **fixed = T1 basal**, **moving = T1 de seguimiento**.
- `type_of_transform='SyN'` en ANTsPy = etapa **afín** + etapa **SyN deformable**, con parámetros por defecto (métrica de información mutua de Mattes; TODO: confirmar parámetros exactos de antspyx 0.6.3).
- Entorno: `.venv_ants` (Python 3.12.10, antspyx 0.6.3), creado el 10-10-2026 20:54 [archivo].

**TODO: el script por lotes ("script del Día 2", citado en `calibracion.py` y `mapa.py`) que aplicó esto a los 40 sujetos no está en el proyecto.** Lo que el resto del código exige de ese script:
- lee `cohort_20v20.csv`;
- escribe `jacobianos/<OASISID>_<Grupo>_Jacobiano.nii.gz` en la grilla del T1 basal (lo comprueban `mapa_repr_2x2.py` y `mapa_longitudinal.py` con `misma_geometria`);
- escribe `cohort_20v20_procesado.csv` con `Tiempo_Minutos` y `Estado_Procesamiento`.

### 2.3 Campo de deformación y Jacobiano — [código] prototipo

```python
jac_img = ants.create_jacobian_determinant_image(domain_image=img_basal, tx=registro['fwdtransforms'][0], do_log=False)
```

- `fwdtransforms[0]` es el **campo de deformación no lineal**. **El Jacobiano no incluye la parte afín**: mide el cambio local que queda *después* de alinear la escala y la forma globales.
- Se calcula en el espacio del basal: J < 1 significa que la región del basal ocupa menos volumen en el seguimiento (contracción).
- `do_log=False`: se guarda J; el log se calcula después.

---

## 3. Control de calidad — [código] `scripts/parte1_jacobianos/calibracion.py`, `diagnostico_jacobianos.py`

`calibracion.py` → `qc_jacobianos_20v20.csv` (10-10 23:21):
- Máscara: vóxeles con J > 0.1.
- Inversiones topológicas: J ≤ 0 (plegamiento de la malla). Estado `APROBADO` si no hay inversiones y J mín > 0.
- Umbrales: J ≤ 0.85 (atrofia severa, ≥ 15 % de pérdida), 0.85–0.95 (moderada), 0.95–1.05 (estable), ≥ 1.15 (expansión).

`diagnostico_jacobianos.py`: compara shape, spacing, origen y dirección de los 29 Jacobianos. Hay geometrías distintas, porque cada uno está en el espacio nativo de su sujeto.

⚠️ TODO: verificar si la máscara J > 0.1 excluye el fondo. Si el fondo tiene J ≈ 1, la mediana se sesga hacia 1 y el % depende del campo de visión.

---

## 4. Biomarcadores — [código] `scripts/parte1_jacobianos/log_jacobiano.py`

Sobre Ω = {x : J(x) > 0.1}:

| Biomarcador | Definición en el código | Nota |
|---|---|---|
| `J_hipocampo_mediano` | mediana de J en Ω | ⚠️ **No usa máscara de hipocampo**: es una mediana global. TODO: renombrar o recalcular |
| `Log_J_mediano` | mediana de log(max(J, 1e-5)) en Ω | |
| `Pct_Atrofia_J085` | 100 · fracción de Ω con J ≤ 0.85 | |
| `Pct_Atrofia_LogJ` | 100 · fracción con log J ≤ log 0.85 | Equivalente a la anterior; no se usa |

Comparación entre grupos: Mann-Whitney U bilateral (Sano_Estable vs Progresion_CDR3) → `violinplot_jacobianos.png`.

Tabla resultante: `datos_jacobianos_reales.csv` (11-10-2026 16:00; 29 filas; columnas `subject, Grupo, J_hipocampo_mediano, Log_J_mediano, Pct_Atrofia_J085`). TODO: la versión del script que escribió este CSV es anterior a la copia actual, que no guarda CSV.

Resultados numéricos: TODO, obtenerlos ejecutando `log_jacobiano.py` (imprime medias por grupo y p de Mann-Whitney).

**Descartado:** `validación.py` ("Jacobiano vs FreeSurfer") **simulaba** los volúmenes FreeSurfer con `np.random` y por eso no se incluye en el repositorio. La copia de `log_jacobiano.py` tampoco incluye el bloque que simulaba espesor entorrinal, MMSE, edad, educación y sexo; ese bloque no afectaba los biomarcadores.

---

## 5. Figuras — `results/parte1_jacobianos/figuras/`

**Convención de colores en todas las figuras: 🔴 rojo = contracción (J < 1, log J < 0) · 🔵 azul = expansión (J > 1, log J > 0).**
**Ninguna figura muestra IDs OASIS, CDR ni años de seguimiento por sujeto.**

Evolución descrita en la primera entrega, con su script de origen:

| # | Figura | Script | Contenido |
|---|---|---|---|
| 1 | `figura_comparativa_jacobiano_20v20.png` | `mapa.py` | Mapas J puros, triplanar, 1 sano vs 1 progresor (los primeros archivos por orden alfabético). J en [0.95, 1.05] transparente, `coolwarm_r` 0.70–1.30. *Regenerada (29-11-2026) con la convención unificada* |
| 2A | ~~`casos_representativos_2x2.png`~~ | Script no encontrado | **Eliminada del repositorio**: mostraba IDs y `Pct_Atrofia_J085` por sujeto. Según su título, eran los casos más cercanos a la mediana. TODO: rehacer con script trazable y sin IDs |
| 2B | ~~`casos_representativos_hipocampo_2x2.png`~~ | Script no encontrado | **Eliminada**: mismos motivos |
| 3 | `mapa_2x2_sexo_grupo.png` | `mapa_imagen_2x2.py` | log J por sexo × grupo, `coolwarm_r`; también genera `mapa_diferencias_sexo.png` (Δ log J, `bwr_r`). *Mapa de color invertido píxel a píxel (29-11-2026); el script ya usa `coolwarm_r`* |
| 3b | `poster_jacobiano_2x2.png` | `mapa_repr_2x2.py` | log J sobre T1w, corte coronal, `bwr_r`, 4 sujetos fijados en el código (sana, sano, conversora, conversor); \|log J\| < 0.02 transparente; 600 dpi. *Etiquetas de ID borradas (29-11-2026); el script ya no las dibuja* |
| 4A | `poster_progresion_demencia.png` | `mapa_longitudinal.py` | CDR 0 → 3, mujer y hombre. Criterio: mayor aumento de CDR (empate → mayor aumento de CDR-SB en las RM). *Línea de ID/CDR/años borrada (29-11-2026); el script ya no la dibuja* |
| 4B | `poster_envejecimiento_normal.png` | `mapa_longitudinal.py` | CDR 0 → 0, mujer y hombre. Criterio: mayor intervalo; reemplazo manual de la mujer sana (fijado en el código). *Igual que 4A* |
| — | `violinplot_jacobianos.png` | `log_jacobiano.py` | Boxplot + swarm de los 3 biomarcadores por grupo, con p de Mann-Whitney |

`mapa_longitudinal.py`: T1 basal y de seguimiento con log J superpuesto (`bwr_r`, α = 0.5), máscara cerebral por umbral (15 % del percentil 98) + apertura morfológica + mayor componente conexa; ventana fija de 170 × 140 mm.

---

## 6. Limitaciones

- Jacobianos en **espacio nativo**: sin comparación vóxel a vóxel entre sujetos, sin promedios grupales, sin MNI. Se usan como biomarcadores individuales.
- Muestra pequeña y desbalanceada (17 vs 12).
- J excluye la componente afín del registro.
- Sin máscara de hipocampo (ver §4).
- Script por lotes y N4 no verificables (ver §2).

## 7. Orden de ejecución

1. `notebooks/00_seleccion_cohorte_mejores_peores.ipynb`
2. TODO: armar `cohort_20v20.csv` (script no encontrado)
3. TODO: script por lotes N4 + SyN + Jacobiano (no encontrado; prototipo en `notebooks/01_...`)
4. `calibracion.py` → QC
5. `diagnostico_jacobianos.py` → geometrías
6. `log_jacobiano.py` → biomarcadores y `violinplot_jacobianos.png`
7. `mapa.py`, `mapa_imagen_2x2.py`, `mapa_repr_2x2.py`, `mapa_longitudinal.py` → figuras
8. `inventario_biomarcadores.py` → inventario de variables OASIS-3 cruzables con los Jacobianos (insumo para la Parte II)
