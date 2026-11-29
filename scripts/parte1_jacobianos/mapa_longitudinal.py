import os
import re
import glob
import numpy as np
import pandas as pd
import ants
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import ndimage as ndi

BASE = r"C:\Barbara_Reyes"
DIR_SUJETOS = os.path.join(BASE, "Magíster_proce")
DIR_JAC = os.path.join(BASE, "jacobianos")
CSV_COHORTE = os.path.join(DIR_SUJETOS, "cohort_20v20_procesado.csv")
CSV_DEMO = os.path.join(BASE, "OASIS3_demographics.csv")
CSV_CDR = glob.glob(os.path.join(DIR_SUJETOS, "OASIS3_data_files", "scans", "UDSb4*", "**", "*.csv"),
                    recursive=True)[0]
DIR_FIG = "figuras_reporte"
DPI = 600
ALPHA = 0.5
UMBRAL = 0.02          # |log J| menor que esto no se pinta
ANCHO, ALTO, MARGEN = 170.0, 140.0, 6.0   # ventana fija en mm

FIGURAS = [
    ("Progresion_CDR3", "poster_progresion_demencia.png", "CONVERSORA", "CONVERSOR"),
    ("Sano_Estable", "poster_envejecimiento_normal.png", "SANA", "SANO"),
]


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


def misma_geometria(a, b):
    return (a.shape == b.shape and np.allclose(a.spacing, b.spacing, atol=1e-3)
            and np.allclose(a.origin, b.origin, atol=1e-2)
            and np.allclose(a.direction, b.direction, atol=1e-3))


def dias(sesion):
    return int(re.search(r"d(\d+)", sesion).group(1))


def ruta_t1(sujeto, sesion, ruta_guardada):
    """Reconstruye la ruta con el nombre de archivo (ASCII) de la cohorte."""
    nombre = os.path.basename(str(ruta_guardada).replace("\\", "/"))
    p = os.path.join(DIR_SUJETOS, f"sub-{sujeto}", sesion, "anat", nombre)
    return p if os.path.exists(p) else None


def cdr_en_rm(cdr, sujeto, sesion):
    x = cdr[cdr.OASISID == sujeto]
    d = dias(sesion)
    r = x.loc[(x.days_to_visit - d).abs().idxmin()]
    return float(r.CDRSUM), float(r.CDRTOT), int(r.days_to_visit - d)


def cargar():
    c = pd.read_csv(CSV_COHORTE)
    demo = pd.read_csv(CSV_DEMO)[["OASISID", "GENDER"]]
    c = c.merge(demo, on="OASISID", how="left")
    c["sexo"] = c.GENDER.map({1: "Hombre", 2: "Mujer"})
    c = c[c.Estado_Procesamiento.astype(str).str.contains("Exitosamente")].copy()
    c["jac"] = c.apply(lambda r: next(iter(sorted(glob.glob(os.path.join(DIR_JAC, f"{r.OASISID}_*.nii.gz")))), None),
                       axis=1)
    c = c[c.jac.notna()].copy()
    c["dCDR"] = c.CDR_Seguimiento - c.CDR_Basal
    c["anios"] = c.Dias_Intervalo / 365.25
    cdr = pd.read_csv(CSV_CDR)
    sb = c.apply(lambda r: cdr_en_rm(cdr, r.OASISID, r.Sesion_Basal), axis=1)
    sf = c.apply(lambda r: cdr_en_rm(cdr, r.OASISID, r.Sesion_Seguimiento), axis=1)
    c["SB_basal_RM"] = [x[0] for x in sb]
    c["SB_seg_RM"] = [x[0] for x in sf]
    c["dSB_RM"] = c.SB_seg_RM - c.SB_basal_RM
    return c


def seleccionar(c, grupo, sexo):
    g = c[(c.Grupo == grupo) & (c.sexo == sexo)]
    if grupo == "Progresion_CDR3":
        # Criterio: mayor aumento de CDR en la cohorte; empate -> mayor aumento de CDR-SB medido en las RM
        return g.sort_values(["dCDR", "dSB_RM"], ascending=False).iloc[0]
    return g.sort_values("Dias_Intervalo", ascending=False).iloc[0]


def mascara(t1):
    m = t1 > 0.15 * np.percentile(t1, 98)
    m = ndi.binary_opening(m, iterations=2)
    lab, n = ndi.label(m)
    if n == 0:
        return m
    tam = ndi.sum(m, lab, range(1, n + 1))
    return ndi.binary_fill_holes(lab == (1 + int(np.argmax(tam))))


def canonico(img):
    """Permuta/voltea ejes (sin remuestrear) a (izq-der, ant-post, inf-sup) con superior hacia arriba.

    Si la cabecera no codifica orientacion (direccion identidad, adquisicion sagital 256x256x128),
    los ejes se asignan por inspeccion visual: (ant-post, inf-sup, izq-der).
    """
    a = img.numpy().astype(np.float32)
    s = np.array(img.spacing, dtype=float)
    d = np.array(img.direction)
    if np.allclose(d, np.eye(3)) and a.shape == (256, 256, 128):
        return np.transpose(a, (2, 0, 1)), s[[2, 0, 1]]
    dom = np.argmax(np.abs(d), axis=0)            # eje fisico (LPS) dominante de cada eje de voxel
    orden = [int(np.where(dom == p)[0][0]) for p in range(3)]
    a = np.transpose(a, orden)
    sg = np.sign(d[dom[orden[2]], orden[2]])
    if sg < 0:                                    # el indice crece hacia inferior
        a = a[:, :, ::-1]
    return np.ascontiguousarray(a), s[orden]


def vista_coronal(img, logj=None):
    """Corte coronal con ejes en mm, superior hacia arriba."""
    v, sp = canonico(img)
    m = mascara(v)
    ys = np.where(m.any(axis=(0, 2)))[0]
    j = int((ys.min() + ys.max()) // 2)   # punto medio antero-posterior de la cabeza
    s0, s2 = sp[0], sp[2]

    def cortar(a):
        return a[:, j, :].T

    out = dict(t1=cortar(v), mask=cortar(m), j=j, s0=s0, s2=s2)
    if logj is not None:
        lj, _ = canonico(logj)
        out["logj"] = cortar(np.log(np.clip(lj, 1e-5, None)))
    rows = np.where(out["mask"].any(axis=1))[0]
    cols = np.where(out["mask"].any(axis=0))[0]
    xc = (cols.min() + cols.max() + 1) / 2 * s0
    ytop = (rows.max() + 1) * s2 + MARGEN
    out["win"] = (xc - ANCHO / 2, xc + ANCHO / 2, ytop - ALTO, ytop)
    out["extent"] = (0, out["t1"].shape[1] * s0, 0, out["t1"].shape[0] * s2)
    return out


def en_ventana(v, a):
    x0, x1, y0, y1 = v["win"]
    s0, s2 = v["s0"], v["s2"]
    sl = (slice(max(int(y0 / s2), 0), max(int(np.ceil(y1 / s2)), 0)),
          slice(max(int(x0 / s0), 0), max(int(np.ceil(x1 / s0)), 0)))
    return a[sl]


def dibujar(eje, v, logj=False, vmax=None):
    x0, x1, y0, y1 = v["win"]
    t1, m = v["t1"], v["mask"]
    lo, hi = np.percentile(t1[m], [2, 98])
    eje.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor="black", edgecolor="none", zorder=-1))
    eje.imshow(t1, cmap="gray", vmin=lo, vmax=hi, origin="lower", extent=v["extent"], interpolation="nearest")
    im = None
    if logj:
        sup = np.ma.masked_where(~m | (np.abs(v["logj"]) < UMBRAL), v["logj"])
        im = eje.imshow(sup, cmap="bwr_r", vmin=-vmax, vmax=vmax, alpha=ALPHA, origin="lower",
                        extent=v["extent"], interpolation="nearest")
    eje.set_xlim(x0, x1)
    eje.set_ylim(y0, y1)
    eje.axis("off")
    return im


def preparar(r):
    jac = leer_ants(r.jac)
    sub = r.OASISID
    pb = ruta_t1(sub, r.Sesion_Basal, r.Ruta_NIfTI_Basal)
    pf = ruta_t1(sub, r.Sesion_Seguimiento, r.Ruta_NIfTI_Seguimiento)
    if pb is None or pf is None:
        print(f"ADVERTENCIA: faltan T1 para {sub}")
        return None
    tb, tf = leer_ants(pb), leer_ants(pf)
    if not misma_geometria(tb, jac):
        print(f"ADVERTENCIA: el T1 basal de {sub} no comparte grilla con el Jacobiano")
        return None
    return dict(r=r, pb=pb, pf=pf, vb=vista_coronal(tb, jac), vf=vista_coronal(tf))


c = cargar()
print("=== SELECCION ===")
# Reemplazos manuales (grupo, sexo) -> sujeto; el sujeto reemplazado se conserva solo para la escala y la comparacion
REEMPLAZOS = {("Sano_Estable", "Mujer"): "OAS31157"}
casos = {}
reemplazados = {}


def describir(grupo, sexo, r, p):
    print(f"{grupo} | {r.OASISID} | {sexo} | CDR basal {r.CDR_Basal:g} -> seguimiento {r.CDR_Seguimiento:g} "
          f"| CDR-SB en RM {r.SB_basal_RM:g} -> {r.SB_seg_RM:g} "
          f"| seguimiento {r.Dias_Intervalo} dias ({r.anios:.1f} anios) | {r.Sesion_Basal} -> {r.Sesion_Seguimiento}")
    print(f"   T1 basal:       {p['pb']}")
    print(f"   T1 seguimiento: {p['pf']}")
    print(f"   Jacobiano:      {r.jac}")
    print(f"   Corte coronal j: basal {p['vb']['j']}, seguimiento {p['vf']['j']}")


for grupo, _, _, _ in FIGURAS:
    for sexo in ("Mujer", "Hombre"):
        r = seleccionar(c, grupo, sexo)
        if (grupo, sexo) in REEMPLAZOS:
            nuevo = c[c.OASISID == REEMPLAZOS[(grupo, sexo)]].iloc[0]
            print(f"*** REEMPLAZO en {grupo}/{sexo}: {r.OASISID} (reemplazado) -> {nuevo.OASISID} (nuevo)")
            reemplazados[(grupo, sexo)] = preparar(r)
            r = nuevo
        p = preparar(r)
        casos[(grupo, sexo)] = p
        if p is None:
            continue
        describir(grupo, sexo, r, p)

validos = [p for p in casos.values() if p]
if not validos:
    raise SystemExit("No hay casos disponibles.")


def datos_ventana(p):
    v = p["vb"]
    return np.abs(en_ventana(v, v["logj"])[en_ventana(v, v["mask"])])


# Escala comun para ambas figuras: se mantiene la original (calculada con el sujeto reemplazado)
ref = [p for k, p in casos.items() if k not in reemplazados and p] + [p for p in reemplazados.values() if p]
vmax = max(float(np.percentile(np.concatenate([datos_ventana(p) for p in ref]), 99)), 1e-3)
print(f"\nEscala comun de color (ambas figuras): log(J) en [-{vmax:.3f}, {vmax:.3f}]  rojo = contraccion, azul = expansion")

# Comparacion de Log-J entre sujeto reemplazado y nuevo (dentro de la mascara de cabeza y de la ventana mostrada)
print("\n=== COMPARACION Log-J ===")
for k, viejo in reemplazados.items():
    nuevo = casos[k]
    for etiqueta, p in (("reemplazado", viejo), ("nuevo", nuevo)):
        v = p["vb"]
        lj = en_ventana(v, v["logj"])
        m = en_ventana(v, v["mask"])
        x = lj[m]
        # mascara de cerebro aproximada: interior de la cabeza erosionada (excluye cuero cabelludo/craneo)
        mi = ndi.binary_erosion(m, iterations=12)
        y = lj[mi]
        print(f"{p['r'].OASISID} ({etiqueta}): cabeza P1/P50/P99 = {np.percentile(x,1):+.3f}/{np.percentile(x,50):+.3f}/"
              f"{np.percentile(x,99):+.3f} | interior P1/P50/P99 = {np.percentile(y,1):+.3f}/{np.percentile(y,50):+.3f}/"
              f"{np.percentile(y,99):+.3f}")
        borde = lj[m & ~mi]
        print(f"     cuero cabelludo/periferia: mediana {np.median(borde):+.3f}, |logJ|>0.3: {np.mean(np.abs(borde)>0.3)*100:.1f}% "
              f"| interior |logJ|>0.3: {np.mean(np.abs(y)>0.3)*100:.1f}%")
        print(f"     contraccion (<-0.2) {np.mean(y<-0.2)*100:.1f}% | expansion (>0.2) {np.mean(y>0.2)*100:.1f}% del interior")

plt.rcParams["font.family"] = "DejaVu Sans"
os.makedirs(DIR_FIG, exist_ok=True)
rutas = []
for grupo, archivo, et_f, et_m in FIGURAS:
    fig = plt.figure(figsize=(17, 12.2), facecolor="white")
    gs = fig.add_gridspec(2, 3, left=0.02, right=0.90, top=0.86, bottom=0.03, wspace=0.03, hspace=0.50)
    im = None
    for i, (sexo, etiqueta) in enumerate((("Mujer", f"MUJER {et_f}"), ("Hombre", f"HOMBRE {et_m}"))):
        p = casos[(grupo, sexo)]
        ejes = [fig.add_subplot(gs[i, k]) for k in range(3)]
        if p is None:
            for e in ejes:
                e.axis("off")
            ejes[1].text(0.5, 0.5, "Sin datos", ha="center", va="center", transform=ejes[1].transAxes, fontsize=20)
            continue
        r = p["r"]
        dibujar(ejes[0], p["vb"])
        im = dibujar(ejes[1], p["vb"], logj=True, vmax=vmax)
        dibujar(ejes[2], p["vf"])
        for e, t in zip(ejes, ("Basal", "Log-J (basal → seguimiento)", "Seguimiento")):
            e.set_title(t, fontsize=20, pad=8)
        pos = ejes[1].get_position()
        fig.text(pos.x0 + pos.width / 2, pos.y1 + 0.075, etiqueta, ha="center", va="bottom",
                 fontsize=32, fontweight="bold")
        # Sin ID, CDR ni años por sujeto en la figura (acuerdo de uso OASIS-3); se imprimen solo en consola.
    if im is not None:
        cax = fig.add_axes([0.925, 0.30, 0.02, 0.40])
        cb = fig.colorbar(im, cax=cax)
        cb.set_label("log(Jacobiano)", fontsize=18, labelpad=10)
        cb.ax.tick_params(labelsize=14)
        cax.text(0.5, 1.04, "Expansión\n(azul)", transform=cax.transAxes, ha="center", va="bottom", fontsize=14)
        cax.text(0.5, -0.04, "Contracción\n(rojo)", transform=cax.transAxes, ha="center", va="top", fontsize=14)
    ruta = os.path.join(DIR_FIG, archivo)
    fig.savefig(ruta, dpi=DPI, facecolor="white")
    plt.close(fig)
    rutas.append(os.path.abspath(ruta))

print("\n=== FIGURAS GENERADAS ===")
for ruta in rutas:
    print(ruta)
