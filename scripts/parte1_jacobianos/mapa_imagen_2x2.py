import os
import re
import glob
import numpy as np
import pandas as pd
import ants
import matplotlib

import matplotlib.pyplot as plt

# ==========================================================
# CONFIGURACION
# ==========================================================

BASE = r"C:\Barbara_Reyes"
CSV_DEMO = os.path.join(BASE, "OASIS3_demographics.csv")
DIRS_JAC = [
    os.path.join(BASE, "jacobianos"),
    os.path.join(BASE, "Magíster_proce", "resultados_jacobiano"),
]
DIR_FIG = "figuras_reporte"
VLIM = 0.05


# ==========================================================
# NORMALIZACION DE IDs
# ==========================================================

def normalizar_id(valor):
    """'sub-OAS30039', ' oas30039 ', 'OAS30039_MR_d0' -> 'OAS30039'."""
    s = str(valor).strip().upper().replace(" ", "")
    m = re.search(r"OAS\d+", s)
    if m:
        return m.group(0)
    return re.sub(r"^SUB[-_]?", "", s)


def normalizar_sexo(valor):
    """OASIS3: 1 = hombre, 2 = mujer. Acepta tambien F/M/Female/Male."""
    s = str(valor).strip().upper()
    if s in ("2", "2.0", "F", "FEMALE", "FEMENINO", "MUJER"):
        return "F"
    if s in ("1", "1.0", "M", "MALE", "MASCULINO", "HOMBRE"):
        return "M"
    return None


# ==========================================================
# DEMOGRAFICO + VERIFICACIONES
# ==========================================================

df_demo = pd.read_csv(CSV_DEMO)
col_id = next((c for c in ("OASISID", "subject", "Subject") if c in df_demo.columns), df_demo.columns[0])
col_sexo = next((c for c in ("GENDER", "sex", "Sex", "SEX") if c in df_demo.columns), None)
if col_sexo is None:
    raise SystemExit("No se encontro columna de sexo en el CSV demografico.")

ids_csv_crudos = df_demo[col_id].astype(str).tolist()
print("=== VERIFICACION DE IDs ===")
print("Muestra IDs CSV:", ids_csv_crudos[:5])

dir_jac = next((d for d in DIRS_JAC if glob.glob(os.path.join(d, "*.nii.gz"))), None)
if dir_jac is None:
    raise SystemExit(f"No hay archivos .nii.gz en: {DIRS_JAC}")
archivos = sorted(glob.glob(os.path.join(dir_jac, "*.nii.gz")))
print("Carpeta Jacobianos:", dir_jac)
print("Muestra archivos:", [os.path.basename(a) for a in archivos[:5]])

ids_jac_crudos = [os.path.basename(a).split("_")[0] for a in archivos]
print("Muestra IDs Jacobianos (crudos):", ids_jac_crudos[:5])

# Deteccion automatica de diferencias de formato
def diagnostico_formato(lista, nombre):
    con_sub = sum(s.lower().startswith("sub-") for s in lista)
    con_esp = sum(s != s.strip() or " " in s for s in lista)
    minus = sum(s != s.upper() for s in lista)
    print(f"  {nombre}: prefijo 'sub-': {con_sub}, con espacios: {con_esp}, con minusculas: {minus}")

diagnostico_formato(ids_csv_crudos, "CSV")
diagnostico_formato(ids_jac_crudos, "Jacobianos")

sexo_dict = {}
for i, s in zip(df_demo[col_id], df_demo[col_sexo]):
    sexo_dict[normalizar_id(i)] = normalizar_sexo(s)

ids_csv_norm = set(sexo_dict)
ids_jac_norm = [normalizar_id(i) for i in ids_jac_crudos]
coinciden = [i for i in ids_jac_norm if i in ids_csv_norm]
sin_match = sorted(set(ids_jac_norm) - ids_csv_norm)
print(f"Jacobianos con ID en CSV (tras normalizar): {len(coinciden)}/{len(ids_jac_norm)}")
if sin_match:
    print("ADVERTENCIA - IDs sin coincidencia en CSV:", sin_match)

# ==========================================================
# CARGA DE MAPAS
# ==========================================================

mujeres_sanas, mujeres_conv = [], []
hombres_sanos, hombres_conv = [], []
descartados = []

for archivo in archivos:
    nombre = os.path.basename(archivo)
    sujeto = normalizar_id(nombre.split("_")[0])
    sexo = sexo_dict.get(sujeto)

    if sexo is None:
        descartados.append((nombre, "sexo/ID no encontrado"))
        continue

    es_sano = "Sano_Estable" in nombre
    es_conv = "Progresion_CDR3" in nombre
    if not (es_sano or es_conv):
        descartados.append((nombre, "grupo no reconocido"))
        continue

    try:
        data = ants.image_read(archivo).numpy()
        data = np.log(np.clip(data, 1e-5, None))
    except Exception as e:
        descartados.append((nombre, f"error de lectura: {e}"))
        continue

    if sexo == "F":
        (mujeres_sanas if es_sano else mujeres_conv).append(data)
    else:
        (hombres_sanos if es_sano else hombres_conv).append(data)

if descartados:
    print("\nArchivos descartados:")
    for n, motivo in descartados:
        print(f"  {n}: {motivo}")

print("\n=== CONTEO POR GRUPO ===")
print("Mujeres sanas:", len(mujeres_sanas))
print("Mujeres conversoras:", len(mujeres_conv))
print("Hombres sanos:", len(hombres_sanos))
print("Hombres conversores:", len(hombres_conv))

grupos = {
    "Mujeres Sanas": mujeres_sanas,
    "Mujeres Conversoras": mujeres_conv,
    "Hombres Sanos": hombres_sanos,
    "Hombres Conversores": hombres_conv,
}
for nombre_g, lista in grupos.items():
    if len(lista) == 0:
        print(f"ADVERTENCIA: grupo vacio -> {nombre_g}")


# ==========================================================
# PROMEDIOS
# ==========================================================

def promedio(lista):
    if len(lista) == 0:
        return None
    formas = {x.shape for x in lista}
    if len(formas) > 1:
        ref = max(formas, key=lambda f: sum(x.shape == f for x in lista))
        print(f"ADVERTENCIA: formas distintas {formas}; se usa {ref}")
        lista = [x for x in lista if x.shape == ref]
    return np.mean(np.stack(lista), axis=0)


MS = promedio(mujeres_sanas)
MC = promedio(mujeres_conv)
HS = promedio(hombres_sanos)
HC = promedio(hombres_conv)


def corte_central(vol):
    return np.rot90(vol[:, :, vol.shape[2] // 2])


os.makedirs(DIR_FIG, exist_ok=True)
figuras_generadas = []

# ==========================================================
# FIGURA 1: 2x2
# ==========================================================

imagenes = [
    (MS, "Mujeres Sanas"),
    (MC, "Mujeres Conversoras"),
    (HS, "Hombres Sanos"),
    (HC, "Hombres Conversores"),
]

if all(v is None for v, _ in imagenes):
    print("ADVERTENCIA: todos los grupos vacios; no se genera la figura 2x2.")
else:
    fig, ax = plt.subplots(2, 2, figsize=(10, 10))
    im = None
    for eje, (vol, titulo) in zip(ax.ravel(), imagenes):
        eje.axis("off")
        if vol is None:
            eje.set_title(f"{titulo}\n(Sin sujetos)")
            continue
        # Convención del proyecto: rojo = contracción (log J < 0), azul = expansión (log J > 0)
        im = eje.imshow(corte_central(vol), cmap="coolwarm_r", vmin=-VLIM, vmax=VLIM)
        eje.set_title(titulo)
    if im is not None:
        fig.colorbar(im, ax=ax.ravel().tolist(), shrink=0.8, label="log(Jacobiano)")
    ruta = os.path.abspath(os.path.join(DIR_FIG, "mapa_2x2_sexo_grupo.png"))
    fig.savefig(ruta, dpi=300, bbox_inches="tight")
    figuras_generadas.append(ruta)
    plt.show()

# ==========================================================
# FIGURA 2: DIFERENCIAS CONVERSOR - SANO
# ==========================================================

def diferencia(conv, sano):
    if conv is None or sano is None or conv.shape != sano.shape:
        return None
    return conv - sano


pares = [
    (diferencia(MC, MS), "Mujeres (Conversoras - Sanas)", "Mujeres", MC, MS),
    (diferencia(HC, HS), "Hombres (Conversores - Sanos)", "Hombres", HC, HS),
]

if all(p[0] is None for p in pares):
    print("ADVERTENCIA: no hay pares completos; no se genera la figura de diferencias.")
else:
    fig, ax = plt.subplots(1, 2, figsize=(10, 5))
    im = None
    for eje, (dif, titulo, sexo_txt, conv, sano) in zip(ax, pares):
        eje.axis("off")
        if dif is None:
            faltan = [n for n, v in (("conversores", conv), ("sanos", sano)) if v is None]
            motivo = "falta " + " y ".join(faltan) if faltan else "formas incompatibles"
            print(f"ADVERTENCIA: sin diferencia para {sexo_txt} ({motivo})")
            eje.set_title(f"{titulo}\n({motivo})")
            continue
        im = eje.imshow(corte_central(dif), cmap="bwr_r", vmin=-VLIM, vmax=VLIM)
        eje.set_title(titulo)
    if im is not None:
        fig.colorbar(im, ax=ax.ravel().tolist(), shrink=0.8, label="Δ log(Jacobiano)")
    ruta = os.path.abspath(os.path.join(DIR_FIG, "mapa_diferencias_sexo.png"))
    fig.savefig(ruta, dpi=300, bbox_inches="tight")
    figuras_generadas.append(ruta)
    plt.show()

# ==========================================================
# RESUMEN FINAL
# ==========================================================

print("\n=== RESUMEN ===")
print("Sujetos por grupo:")
for nombre_g, lista in grupos.items():
    print(f"  {nombre_g}: {len(lista)}")
print("Sujetos por sexo:")
print("  Mujeres:", len(mujeres_sanas) + len(mujeres_conv))
print("  Hombres:", len(hombres_sanos) + len(hombres_conv))
print("Figuras generadas:")
for r in figuras_generadas:
    print(" ", r)
if not figuras_generadas:
    print("  (ninguna)")
print("\nListo.")
