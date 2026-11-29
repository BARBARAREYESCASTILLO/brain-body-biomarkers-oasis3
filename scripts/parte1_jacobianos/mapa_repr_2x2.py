import os
import re
import glob
import numpy as np
import pandas as pd
import ants
import matplotlib

import matplotlib.pyplot as plt
from scipy import ndimage as ndi

BASE = r"C:\Barbara_Reyes"
DIR_SUJETOS = os.path.join(BASE, "Magíster_proce")
DIR_JAC = os.path.join(BASE, "jacobianos")
CSV_CRUCE = os.path.join(BASE, "cruce_pdim_sexo_29sujetos.csv")
DIR_FIG = "figuras_reporte"
SALIDA = "poster_jacobiano_2x2.svg"
SALIDA2 = "poster_jacobiano_2x2.png"
DPI = 600
ALPHA = 0.5
UMBRAL_TRANSPARENCIA = 0.02  # |log J| menor que esto no se pinta (evita velar el T1)

# fila 0: Sana, fila 1: Conversora | columna 0: Mujeres, columna 1: Hombres
SUJETOS = {
    (0, 0): "OAS30251",
    (0, 1): "OAS30220",
    (1, 0): "OAS30403",
    (1, 1): "OAS30471",
}
TITULO_COL = ["MUJERES", "HOMBRES"]
TITULO_FILA = ["SANOS", "CONVERSORES"]


def normalizar_id(v):
    s = str(v).strip().upper().replace(" ", "")
    m = re.search(r"OAS\d+", s)
    return m.group(0) if m else s


def normalizar_sexo(v):
    s = str(v).strip().upper()
    if s in ("2", "2.0", "F", "FEMALE", "MUJER", "FEMENINO"):
        return "Mujer"
    if s in ("1", "1.0", "M", "MALE", "HOMBRE", "MASCULINO"):
        return "Hombre"
    return "?"


def cargar_tabla():
    df = pd.read_csv(CSV_CRUCE)
    col_id = next((c for c in ("subject", "OASISID", "Subject") if c in df.columns), df.columns[0])
    col_sexo = next(c for c in df.columns if c.lower() in ("sexo", "sex", "gender"))
    col_grupo = next(c for c in df.columns if c.lower() == "grupo")
    return pd.DataFrame({
        "subject": df[col_id].map(normalizar_id),
        "sexo": df[col_sexo].map(normalizar_sexo),
        "grupo": df[col_grupo].astype(str).str.strip(),
    }).set_index("subject")


def localizar_jacobiano(sujeto):
    r = sorted(glob.glob(os.path.join(DIR_JAC, f"{sujeto}*.nii.gz")))
    return r[0] if r else None


def misma_geometria(a, b):
    return (a.shape == b.shape
            and np.allclose(a.spacing, b.spacing, atol=1e-3)
            and np.allclose(a.origin, b.origin, atol=1e-2)
            and np.allclose(a.direction, b.direction, atol=1e-3))


def leer_ants(ruta):
    """ITK no abre rutas absolutas con caracteres no ASCII (Magíster); se lee con ruta relativa."""
    try:
        return ants.image_read(ruta)
    except RuntimeError:
        cwd = os.getcwd()
        try:
            os.chdir(os.path.dirname(ruta))
            return ants.image_read(os.path.basename(ruta))
        finally:
            os.chdir(cwd)


def localizar_t1(sujeto, jac_img):
    """T1w original cuya grilla coincide con la del Jacobiano (sin remuestrear)."""
    cands = sorted(glob.glob(os.path.join(DIR_SUJETOS, f"sub-{sujeto}", "ses-*", "anat", "*T1w.nii.gz")))
    for c in cands:
        t1 = leer_ants(c)
        if misma_geometria(t1, jac_img):
            return c, t1
    return None, None


def mascara_cerebro(t1):
    m = t1 > 0.15 * np.percentile(t1, 98)
    m = ndi.binary_opening(m, iterations=2)
    lab, n = ndi.label(m)
    if n == 0:
        return m
    tam = ndi.sum(m, lab, range(1, n + 1))
    m = lab == (1 + int(np.argmax(tam)))
    return ndi.binary_fill_holes(m)


def preparar(sujeto, fila):
    jac_path = localizar_jacobiano(sujeto)
    if jac_path is None:
        print(f"ADVERTENCIA: sin Jacobiano para {sujeto}")
        return None
    jac = leer_ants(jac_path)
    t1_path, t1 = localizar_t1(sujeto, jac)
    if t1_path is None:
        print(f"ADVERTENCIA: sin T1w con la misma geometria que el Jacobiano de {sujeto}")
        return None

    # Solo permuta/voltea ejes (sin remuestrear); mismo procedimiento para ambos
    t1_r = ants.reorient_image2(t1, "RAI")
    jac_r = ants.reorient_image2(jac, "RAI")
    t1v = t1_r.numpy().astype(np.float32)
    logj = np.log(np.clip(jac_r.numpy(), 1e-5, None))
    assert t1v.shape == logj.shape

    mask = mascara_cerebro(t1v)
    ys = np.where(mask.any(axis=(0, 2)))[0]
    j = int((ys.min() + ys.max()) // 2)  # punto medio antero-posterior del cerebro

    d = np.array(jac_r.direction)
    sup_arriba = d[2, 2] > 0  # k crece hacia superior
    return dict(sujeto=sujeto, grupo=fila.grupo, sexo=fila.sexo, t1_path=t1_path, jac_path=jac_path,
                t1=t1v, logj=logj, mask=mask, j=j, sup_arriba=sup_arriba, orient=t1_r.orientation)


tabla = cargar_tabla()
casos = {}
print("=== SUJETOS ===")
for pos, s in SUJETOS.items():
    if s not in tabla.index:
        print(f"ADVERTENCIA: {s} no esta en {CSV_CRUCE}")
        casos[pos] = None
        continue
    c = preparar(s, tabla.loc[s])
    casos[pos] = c
    if c:
        print(f"Sujeto: {c['sujeto']} | Sexo: {c['sexo']} | Grupo: {c['grupo']}")
        print(f"  T1w usado:      {c['t1_path']}")
        print(f"  Jacobiano usado: {c['jac_path']}")
        print(f"  Corte coronal j={c['j']} (punto medio antero-posterior del cerebro), orientacion {c['orient']}")

validos = [c for c in casos.values() if c]
if not validos:
    raise SystemExit("No hay casos disponibles para graficar.")

# Ventana de visualizacion de tamano fisico fijo (mm = voxeles, spacing 1 mm) desde el tope de la
# cabeza; evita mandibula/cuello y deja los 4 paneles del mismo tamano.
ANCHO, ALTO, MARGEN = 170, 140, 6


def ventana(c):
    """Ventana de tamano fijo (puede salir del array; el fondo queda negro)."""
    ms = c["mask"][:, c["j"], :].T
    cols = np.where(ms.any(axis=0))[0]
    rows = np.where(ms.any(axis=1))[0]
    x0 = int((cols.min() + cols.max()) // 2) - ANCHO // 2
    if c["sup_arriba"]:
        y1 = rows.max() + MARGEN
        y0 = y1 - ALTO
    else:
        y0 = rows.min() - MARGEN
        y1 = y0 + ALTO
    return x0, x0 + ANCHO, int(y0), int(y1)


# Escala comun simetrica (percentil 99 de |log J| dentro de la ventana mostrada)
vals = []
for c in validos:
    x0, x1, y0, y1 = ventana(c)
    sl = (slice(max(y0, 0), max(y1, 0)), slice(max(x0, 0), max(x1, 0)))
    lj = c["logj"][:, c["j"], :].T[sl]
    ms = c["mask"][:, c["j"], :].T[sl]
    vals.append(np.abs(lj[ms]))
vmax = max(float(np.percentile(np.concatenate(vals), 99)), 1e-3)
print(f"\nEscala comun de color: log(J) en [-{vmax:.3f}, {vmax:.3f}]  (rojo = contraccion, azul = expansion)")

plt.rcParams["font.family"] = "DejaVu Sans"
fig, ax = plt.subplots(2, 2, figsize=(13, 11.5), facecolor="white")
fig.subplots_adjust(left=0.1, right=0.86, top=0.88, bottom=0.05, wspace=0.04, hspace=0.12)
im = None

for (r, k), c in casos.items():
    eje = ax[r, k]
    eje.axis("off")
    if c is None:
        eje.text(0.5, 0.5, "Sin datos", ha="center", va="center", transform=eje.transAxes, fontsize=18)
        continue
    j = c["j"]
    t1s = c["t1"][:, j, :].T
    lj = c["logj"][:, j, :].T
    ms = c["mask"][:, j, :].T
    origen = "lower" if c["sup_arriba"] else "upper"

    lo, hi = np.percentile(t1s[ms], [2, 98])
    x0, x1, y0, y1 = ventana(c)

    eje.imshow(t1s, cmap="gray", vmin=lo, vmax=hi, origin=origen, interpolation="nearest")
    sup = np.ma.masked_where(~ms | (np.abs(lj) < UMBRAL_TRANSPARENCIA), lj)
    im = eje.imshow(sup, cmap="bwr_r", vmin=-vmax, vmax=vmax, alpha=ALPHA,
                    origin=origen, interpolation="nearest")
    eje.set_xlim(x0, x1)
    eje.set_ylim((y0, y1) if origen == "lower" else (y1, y0))
    eje.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor="black", edgecolor="none", zorder=-1))
    # Sin ID del sujeto en la figura (acuerdo de uso OASIS-3).

for k in range(2):
    ax[0, k].set_title(TITULO_COL[k], fontsize=30, fontweight="bold", pad=22)
for r in range(2):
    ax[r, 0].text(-0.06, 0.5, TITULO_FILA[r], transform=ax[r, 0].transAxes, rotation=90,
                  ha="right", va="center", fontsize=26, fontweight="bold")

if im is not None:
    cax = fig.add_axes([0.89, 0.3, 0.025, 0.4])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("log(Jacobiano)", fontsize=18, labelpad=12)
    cb.ax.tick_params(labelsize=14)
    # bwr_r: valores negativos (contraccion) abajo en rojo, positivos (expansion) arriba en azul
    cb.ax.text(0.5, 1.04, "Expansión", transform=cb.ax.transAxes, ha="center", va="bottom",
               fontsize=14, color="#3b4cc0", fontweight="bold")
    cb.ax.text(0.5, -0.04, "Contracción", transform=cb.ax.transAxes, ha="center", va="top",
               fontsize=14, color="#b40426", fontweight="bold")

fig.suptitle("Jacobiano sobre T1w - corte coronal", fontsize=26, fontweight="bold", y=1.0)

os.makedirs(DIR_FIG, exist_ok=True)
ruta = os.path.abspath(os.path.join(DIR_FIG, SALIDA))
fig.savefig(ruta, dpi=DPI, bbox_inches="tight", facecolor="white")
plt.show()
print("\nFigura guardada en:", ruta)

ruta = os.path.abspath(os.path.join(DIR_FIG, SALIDA2))
fig.savefig(ruta, dpi=DPI, bbox_inches="tight", facecolor="white")
plt.show()
print("\nFigura guardada en:", ruta)