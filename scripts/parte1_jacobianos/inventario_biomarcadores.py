import re, glob, os
import pandas as pd

RAIZ = r"C:\Barbara_Reyes"
D = os.path.join(RAIZ, "Magíster_proce", "OASIS3_data_files", "scans")
ARCHIVOS = [
    os.path.join(RAIZ, "cruce_pdim_sexo_29sujetos.csv"),
    os.path.join(RAIZ, "datos_jacobianos_reales.csv"),
    os.path.join(RAIZ, "cohort_20v20.csv"),
    os.path.join(RAIZ, "cohort_20v20_procesado.csv"),
    os.path.join(RAIZ, "OASIS3_demographics.csv"),
] + [f for f in glob.glob(os.path.join(D, "**", "*.csv"), recursive=True)
     if re.search(r"(Freesurfer_output|_PUP|amyloid_centiloid|braak|UDSb4_cdr|UDSc1|UDSb7|UDSa1_participant|UDSd1)", f)
     and "demographics.csv" not in f]

PAT = re.compile(r"hippocamp|entorhinal|amygdala|parahippocampal|ventricle|brainseg|etiv|icv|mmse|cdr|"
                 r"education|^age|age$|sex|gender|apoe|faq|memory|memory|pct_atrofia|j_hipocampo|log_j|"
                 r"centiloid|tau|braak|^educ|intracranial|cortexvol|totalgray|corticalwhite|^bills|^ses$", re.I)
EXCL = re.compile(r"(_se$|_sd$|_std|_json|_nvox|_sa$|^ID$|Segmentation|_vol_SE|ctx_|FSId|Brainstem)", re.I)

# (patrón, prioridad, motivo)
REGLAS = [
    (r"Hippocampus_volume|^TOTAL_HIPPOCAMPUS|Amygdala_volume|entorhinal_|parahippocampal_", "Alta", "Atrofia medial temporal; directamente comparable con J hipocampal"),
    (r"^lhCortexVol|^BrainSegVol$|^BrainSegVolNotVent$", "Alta", "Volumen cerebral y normalizador (ICV/eTIV)"),
    (r"^Left-Lateral-Ventricle$|^Right-Lateral-Ventricle$|^(Left|Right)-Inf-Lat-Vent$|^3rd-Ventricle$|^4th-Ventricle$|ventricle", "Media", "Expansión ventricular, marcador de atrofia global"),
    (r"^CDRTOT$|^CDR_|^cdr$|^CDRSUM$|^sumbox$|^MMSE$|^mmse$|^commun$|^memory$|^MEMORY$", "Alta", "Gravedad clínica/cognitiva"),
    (r"^Centil|centiloid|^Tauopathy|braak|AV45|PIB", "Alta", "Patología amiloide/tau"),
    (r"^PET_fSUVR_TOT_", "Media", "Tau PET regional (muestra pequena)"),
    (r"^J_hipocampo|^Log_J|^Pct_Atrofia", "Objetivo", "Variable Jacobiana (objetivo)"),
    (r"^APOE|apoe", "Media", "Factor genético de riesgo"),
    (r"^FAQ|^faq|^bills|^taxes|^shopping|^games|^stove|^mealprep|^events|^payattn|^remdates|^travel", "Media", "Estado funcional"),
    (r"^Age|^age|^ageAtEntry|^EDUC|^Education|^educ", "Media", "Covariable demográfica"),
    (r"^GENDER|^SEX|^sex|^sexo", "Media", "Covariable (sexo)"),
]


def prioridad(c):
    for p, pr, m in REGLAS:
        if re.search(p, c, re.I):
            return pr, m
    return "Baja", "Covariable/marcador secundario"


filas = []
for f in ARCHIVOS:
    if not os.path.exists(f):
        continue
    try:
        df = pd.read_csv(f, low_memory=False)
    except Exception as e:
        print("No se pudo leer", f, e)
        continue
    for c in df.columns:
        if PAT.search(c) and not EXCL.search(c):
            nn = int(df[c].notna().sum())
            filas.append((c, os.path.basename(f), nn, len(df) - nn, len(df)))

inv = pd.DataFrame(filas, columns=["columna", "archivo", "no_nulos", "nulos", "n"])
inv[["prioridad", "motivo"]] = inv["columna"].apply(lambda c: pd.Series(prioridad(c)))
inv = inv.drop_duplicates(["columna", "archivo"])
inv = inv[~((inv.columna == "age at visit") & ~inv.archivo.str.contains("UDSb4"))]

# ---- Resumen compacto: PUP se agrupa por región/métrica ----
def es_pup_detalle(r):
    return "PUP" in r.archivo and not re.fullmatch(r"PET_fSUVR_(TOT_(HIPPOCAMPUS|AMYGDALA|WM_ENTORHINAL))", r.columna)

inv_util = inv[~inv.apply(es_pup_detalle, axis=1)].copy()
n_pup_omit = int(inv.apply(es_pup_detalle, axis=1).sum())

# ---- Cobertura en los 29 sujetos del estudio ----
coh = pd.read_csv(os.path.join(RAIZ, "cruce_pdim_sexo_29sujetos.csv"))
col_id = [c for c in coh.columns if c.lower() in ("subject", "oasisid", "id")][0]
ids = set(coh[col_id].astype(str).str.extract(r"(OAS\d+)")[0].dropna())
cob = {}
for f in ARCHIVOS:
    b = os.path.basename(f)
    if not any(k in b for k in ["Freesurfer_output", "OASIS3_PUP", "centiloid", "UDSb4_cdr", "braak", "UDSb7", "demographics"]):
        continue
    df = pd.read_csv(f, low_memory=False)
    ic = [c for c in df.columns if df[c].astype(str).str.contains(r"OAS\d+").any()][:1]
    if ic:
        s = df[ic[0]].astype(str).str.extract(r"(OAS\d+)")[0]
        cob[b] = (len(ids & set(s.dropna())), int(s.isin(ids).sum()))

orden = {"Objetivo": 0, "Alta": 1, "Media": 2, "Baja": 3}
inv_util["o"] = inv_util["prioridad"].map(orden)
inv_util = inv_util.sort_values(["o", "archivo", "columna"])

L = []
L.append("INVENTARIO DE BIOMARCADORES OASIS3 (solo lectura; sin graficos)")
L.append("=" * 70)
L.append("\n1) COINCIDENCIAS (columna | archivo | no nulos | nulos)  [N filas]\n")
for pr in ["Objetivo", "Alta", "Media", "Baja"]:
    sub = inv_util[inv_util.prioridad == pr]
    L.append(f"--- Prioridad {pr} ({len(sub)}) ---")
    for r in sub.itertuples():
        L.append(f"{r.columna} | {r.archivo} | {r.no_nulos} | {r.nulos}  [{r.n}]  -> {r.motivo}")
    L.append("")
L.append(f"(Omitidas {n_pup_omit} columnas PUP redundantes: BP, rsf, L/R; se conserva fSUVR_TOT.)\n")

L.append("2) COBERTURA EN LOS 29 SUJETOS (sujetos con dato | filas/sesiones)")
for k, (a, b) in cob.items():
    L.append(f"{k}: {a}/29 sujetos | {b} filas")
L.append("")

L.append("3) TOP BIOMARCADORES ALZHEIMER DISPONIBLES")
top = [
 ("Alta", "Left/Right-Hippocampus_volume, TOTAL_HIPPOCAMPUS_VOLUME (FreeSurfer)", "Atrofia hipocampal, biomarcador estructural central"),
 ("Alta", "lh/rh_entorhinal_volume y _thickness (FreeSurfer)", "Primera region afectada (Braak I-II)"),
 ("Alta", "Left/Right-Amygdala_volume (FreeSurfer)", "Atrofia temporal medial"),
 ("Alta", "lh/rh_parahippocampal_volume y _thickness", "Region medial temporal"),
 ("Alta", "CDRTOT, CDRSUM, MMSE, memory (UDSb4)", "Gravedad clinica y cognitiva"),
 ("Alta", "Centiloid_fSUVR_TOT_CORTMEAN (amiloide)", "Patologia amiloide"),
 ("Alta", "Tauopathy, Braak1_2/3_4/5_6 (AV1451)", "Patologia tau"),
 ("Media", "Left/Right-Lateral-Ventricle_volume, 3rd-Ventricle_volume", "Expansion ventricular"),
 ("Media", "CortexVol, TotalGrayVol, CorticalWhiteMatterVol", "Atrofia global"),
 ("Media", "APOE (demographics)", "Riesgo genetico"),
 ("Media", "FAQ items (BILLS, TAXES, ... en UDSb7)", "Estado funcional (no existe total FAQ; habria que sumar items)"),
 ("Media", "PET_fSUVR_TOT_HIPPOCAMPUS / AMYGDALA / WM_ENTORHINAL (tau PUP)", "Tau regional, muestra pequena"),
 ("Baja", "AgeatEntry, EDUC, GENDER, SES", "Covariables"),
 ("Baja", "IntraCranialVol (eTIV/ICV)", "Normalizador, no biomarcador (BrainSegVol no existe)"),
]
for p, c, m in top:
    L.append(f"[{p}] {c} - {m}")
L.append("")

L.append("4) TOP PARA CORRELACIONAR con Pct_Atrofia_J085, J_hipocampo_mediano, Log_J_mediano")
L.append("   (J<1 = contraccion; mayor Pct_Atrofia / menor J / Log_J mas negativo = mas atrofia)")
corr = [
 ("Alta", "TOTAL_HIPPOCAMPUS_VOLUME / Left-Right-Hippocampus_volume", "Validacion directa del Jacobiano hipocampal. Normalizar por IntraCranialVol. Esperado: J menor <-> volumen menor; Pct_Atrofia mayor <-> volumen menor"),
 ("Alta", "lh/rh_entorhinal_volume y thickness", "Atrofia temprana"),
 ("Alta", "CDRSUM / CDRTOT / MMSE (visita mas cercana al T1w basal)", "Relacion con gravedad clinica; CDR es la base del grupo, ojo circularidad"),
 ("Alta", "Left/Right-Lateral-Ventricle_volume", "Expansion ventricular correlaciona con contraccion parenquimatosa"),
 ("Media", "Left/Right-Amygdala_volume, parahippocampal", "Region medial temporal"),
 ("Media", "Centiloid_fSUVR_TOT_CORTMEAN, Tauopathy", "Patologia; cobertura parcial segun sujeto"),
 ("Media", "memory, FAQ (suma de items)", "Dominio de memoria / funcional"),
 ("Baja", "CortexVol, TotalGrayVol", "Atrofia global, poco especifica"),
 ("Baja/Covariable", "AgeatEntry, GENDER, EDUC, APOE, IntraCranialVol", "Ajuste en modelos; no correlacionar como biomarcador"),
]
for p, c, m in corr:
    L.append(f"[{p}] {c} - {m}")
L.append("")
L.append("NOTAS")
L.append("- Los volumenes FreeSurfer son de sesion FS, no del T1w exacto usado para el Jacobiano: emparejar por dias al T1w basal (OASISID + days_to_visit).")
L.append("- Con n=29 usar Spearman y reportar IC; evitar multiples comparaciones sin correccion.")

out = os.path.join(RAIZ, "Magíster_proce", "inventario_biomarcadores.txt")
with open(out, "w", encoding="utf-8") as fh:
    fh.write("\n".join(L))
print("\n".join(L))
print("\nGuardado:", out)
