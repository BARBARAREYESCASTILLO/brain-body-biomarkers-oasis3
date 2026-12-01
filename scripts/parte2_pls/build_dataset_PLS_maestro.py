import glob
import numpy as np
import pandas as pd

BASE = r"C:\Barbara_Reyes\OASIS3_data_files\scans\\"
OUT = r"C:\Barbara_Reyes\\"
rd = lambda p: pd.read_csv(glob.glob(BASE + p, recursive=True)[0])

demo = rd("demo*/**/*.csv")
demo = demo.rename(columns={"GENDER": "Gender"})
subjects = demo["OASISID"].unique()

# --- Estructurales (FreeSurfer): ancla de cada sujeto ---
fs = rd("FS*/**/*.csv")
fs = fs[~fs["FS QC Status"].astype(str).str.lower().str.startswith("quarantined")].copy()
fs["day"] = fs["MR_session"].str.extract(r"_d(\d+)$")[0].astype(float)
fs = fs.dropna(subset=["TOTAL_HIPPOCAMPUS_VOLUME", "IntraCranialVol", "day"])
fs = fs.sort_values(["Subject", "day"]).groupby("Subject").first().reset_index()
anchor = fs.set_index("Subject")[["day", "TOTAL_HIPPOCAMPUS_VOLUME", "IntraCranialVol"]]
anchor = anchor.rename(columns={"day": "Anchor_day"})

# --- Tablas longitudinales con days_to_visit ---
def clean(df, col, lo=None, hi=None, bad=()):
    df[col] = pd.to_numeric(df[col], errors="coerce")
    df.loc[df[col].isin(bad), col] = np.nan
    if lo is not None:
        df.loc[(df[col] < lo) | (df[col] > hi), col] = np.nan
    return df

phys = rd("UDSb1*/**/*.csv")
phys = clean(phys, "HEIGHT", 45, 85)    # pulgadas
phys = clean(phys, "WEIGHT", 70, 500)   # libras
phys = clean(phys, "BPSYS", 70, 260)
phys = clean(phys, "BPDIAS", 30, 150)
cdr = rd("UDSb4*/**/*.csv")
cdr = clean(cdr, "CDRTOT", 0, 3)
cdr = clean(cdr, "MMSE", 0, 30)
hh = rd("UDSa5*/**/*.csv")
for c in ["HYPERTEN", "DIABETES"]:
    hh[c] = pd.to_numeric(hh[c], errors="coerce")
    hh[c] = hh[c].map({0: 0, 1: 1, 2: 1})  # 1=activo, 2=remoto -> antecedente; 9=desconocido -> NaN
cen = rd("Centil*/**/*.csv").rename(columns={"subject_id": "OASISID", "oasis_session_id": "OASIS_session_label"})
cen["days_to_visit"] = cen["OASIS_session_label"].str.extract(r"_d(\d+)$")[0].astype(float)

# Sin ancla estructural: se usa la primera visita CDR para no perder al sujeto
first_cdr = cdr.groupby("OASISID")["days_to_visit"].min()
anchor_day = anchor["Anchor_day"].reindex(subjects)
src = pd.Series(np.where(anchor_day.notna(), "FreeSurfer", "CDR_primera_visita"), index=subjects)
anchor_day = anchor_day.fillna(first_cdr.reindex(subjects))
A = pd.DataFrame({"OASISID": subjects, "Anchor_day": anchor_day.values, "Anchor_source": src.values})


def nearest(df, cols, suffix):
    """Visita más cercana al ancla, entre visitas con dato en cols (no imputa)."""
    d = df[["OASISID", "days_to_visit"] + cols].merge(A[["OASISID", "Anchor_day"]], on="OASISID")
    d = d.dropna(subset=cols, how="all").dropna(subset=["Anchor_day", "days_to_visit"])
    d["gap"] = (d["days_to_visit"] - d["Anchor_day"]).abs()
    d = d.sort_values(["OASISID", "gap", "days_to_visit"]).groupby("OASISID").first()
    return d[cols + ["gap"]].rename(columns={"gap": f"Gap_days_{suffix}"})


# Peso/altura/PA: se toman de la misma visita para que BMI y MAP sean coherentes
phys_n = nearest(phys.dropna(subset=["HEIGHT", "WEIGHT"]), ["HEIGHT", "WEIGHT"], "BMI")
sbp_n = nearest(phys.dropna(subset=["BPSYS", "BPDIAS"]), ["BPSYS", "BPDIAS"], "BP")
cdr_n = nearest(cdr[["OASISID", "days_to_visit", "CDRTOT"]], ["CDRTOT"], "CDR")
mmse_n = nearest(cdr[["OASISID", "days_to_visit", "MMSE"]], ["MMSE"], "MMSE")
htn_n = nearest(hh[["OASISID", "days_to_visit", "HYPERTEN"]], ["HYPERTEN"], "HTN")
dm_n = nearest(hh[["OASISID", "days_to_visit", "DIABETES"]], ["DIABETES"], "DM")
lm = rd("pychom*/**/*.csv")
lm = clean(lm, "logmem", 0, 50)
lm_n = nearest(lm[["OASISID", "days_to_visit", "logmem"]], ["logmem"], "LM")
brk = rd("Braak*/**/*.csv").rename(columns={"OASIS_ID": "OASISID"})
brk["days_to_visit"] = brk["OASIS_session_label"].str.extract(r"_d(\d+)$")[0].astype(float)
brk = clean(brk, "Braak3_4")
brk_n = nearest(brk[["OASISID", "days_to_visit", "Braak3_4"]], ["Braak3_4"], "Braak")
cen_n = nearest(cen[["OASISID", "days_to_visit", "Centiloid_fSUVR_rsf_TOT_CORTMEAN"]],
                ["Centiloid_fSUVR_rsf_TOT_CORTMEAN"], "Centiloid")

M = A.merge(demo[["OASISID", "AgeatEntry", "Gender", "EDUC", "APOE"]], on="OASISID", how="left")
M["Age"] = M["AgeatEntry"] + M["Anchor_day"] / 365.25
M["APOE"] = pd.to_numeric(M["APOE"], errors="coerce")
M["APOE4_carrier"] = np.where(M["APOE"].isna(), np.nan, M["APOE"].astype("Int64").astype(str).str.contains("4").astype(float))
for t in [htn_n, dm_n, phys_n, sbp_n, cen_n, lm_n, brk_n, anchor.drop(columns="Anchor_day"), cdr_n, mmse_n]:
    M = M.merge(t, left_on="OASISID", right_index=True, how="left")
M = M.rename(columns={"HYPERTEN": "Hypertension", "DIABETES": "Diabetes",
                      "Centiloid_fSUVR_rsf_TOT_CORTMEAN": "Centiloid", "Braak3_4": "Braak", "logmem": "Logical_Memory", "HEIGHT": "Height_in", "WEIGHT": "Weight_lb"})
M["Weight"] = M["Weight_lb"] * 0.45359237   # kg
M["Height"] = M["Height_in"] * 2.54          # cm
M["BMI"] = M["Weight"] / (M["Height"] / 100) ** 2
M["MAP"] = M["BPDIAS"] + (M["BPSYS"] - M["BPDIAS"]) / 3
M["Hippo_norm"] = M["TOTAL_HIPPOCAMPUS_VOLUME"] / M["IntraCranialVol"]

cols = ["OASISID", "Age", "Gender", "EDUC", "APOE", "APOE4_carrier", "Hypertension", "Diabetes",
        "Weight", "Height", "BMI", "BPSYS", "BPDIAS", "MAP", "Centiloid",
        "TOTAL_HIPPOCAMPUS_VOLUME", "IntraCranialVol", "Hippo_norm", "CDRTOT", "MMSE", "Braak", "Logical_Memory",
        "Anchor_day", "Anchor_source", "Gap_days_BMI", "Gap_days_BP", "Gap_days_HTN", "Gap_days_DM",
        "Gap_days_Centiloid", "Gap_days_LM", "Gap_days_Braak", "Gap_days_CDR", "Gap_days_MMSE"]
M = M[cols]
M.to_csv(OUT + "dataset_PLS_maestro.csv", index=False)

vars_ = cols[1:23]
cov = pd.DataFrame({"Variable": vars_,
                    "N_con_dato": [int(M[v].notna().sum()) for v in vars_]})
cov["N_total"] = len(M)
cov["Cobertura_pct"] = (cov["N_con_dato"] / len(M) * 100).round(2)
cov["Faltantes_pct"] = (100 - cov["Cobertura_pct"]).round(2)
cov.sort_values("Cobertura_pct", ascending=False).to_csv(OUT + "reporte_cobertura_PLS.csv", index=False)

num = [v for v in vars_ if v != "APOE"]  # APOE es código genotipo; se usa APOE4_carrier
C = M[num].corr(method="pearson", min_periods=10)
C.round(3).to_csv(OUT + "matriz_correlaciones_preliminar_PLS.csv")
Nn = pd.DataFrame({a: {b: int((M[a].notna() & M[b].notna()).sum()) for b in num} for a in num})
Nn.to_csv(OUT + "matriz_correlaciones_preliminar_PLS_N.csv")

PRINCIPAL = ["Age", "Gender", "EDUC", "APOE4_carrier", "BMI", "MAP", "Hypertension", "Diabetes",
             "Centiloid", "Hippo_norm", "CDRTOT", "MMSE"]
COGNITIVO = ["Age", "Gender", "EDUC", "APOE4_carrier", "Centiloid", "Braak", "Hippo_norm",
             "CDRTOT", "MMSE", "Logical_Memory"]
lines = [f"N total de sujetos en el maestro: {len(M)}", "",
         "N DISPONIBLE POR VARIABLE (maestro)", f"{'Variable':28s}{'N':>6s}{'%NA':>8s}"]
for v in vars_:
    n = int(M[v].notna().sum())
    lines.append(f"{v:28s}{n:6d}{100 - n / len(M) * 100:8.2f}")
for name, vs in [("principal", PRINCIPAL), ("cognitivo", COGNITIVO)]:
    D = M[["OASISID"] + vs]
    D.to_csv(OUT + f"dataset_PLS_{name}.csv", index=False)
    cc = D[vs].dropna()
    D[vs].corr(method="pearson").round(4).to_csv(OUT + f"correlaciones_PLS_{name}.csv")
    lines += ["", f"=== dataset_PLS_{name}.csv ({len(vs)} variables) ===",
              f"{'Variable':28s}{'N':>6s}{'%NA':>8s}"]
    for v in vs:
        n = int(D[v].notna().sum())
        lines.append(f"{v:28s}{n:6d}{100 - n / len(D) * 100:8.2f}")
    lines += [f"Sujetos en el archivo (sin eliminar): {len(D)}",
              f"N completo (complete-case): {len(cc)} ({len(cc) / len(D) * 100:.2f}%)",
              f"Sujetos que quedarian fuera solo al aplicar complete-case: {len(D) - len(cc)}",
              "NA por variable entre los sujetos incompletos:"]
    miss = D[vs][D[vs].isna().any(axis=1)].isna().sum().sort_values(ascending=False)
    lines += [f"  {k:26s}{int(x):5d}" for k, x in miss.items() if x > 0]
lines += ["", "Notas: Braak = Braak3_4 (SUVR tau AV1451, continua); sin imputacion; los CSV conservan todos los sujetos con NA."]
open(OUT + "reporte_PLS_datasets.txt", "w", encoding="utf-8").write("\n".join(lines))
print("\n".join(lines))
print(M.shape)
