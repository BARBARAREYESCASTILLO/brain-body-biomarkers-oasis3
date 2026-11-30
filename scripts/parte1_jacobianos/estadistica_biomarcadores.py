"""Resultados cuantitativos de la Parte I: QC y comparación sanos estables vs conversores.

Entrada (no versionada): qc_jacobianos_20v20.csv, Magíster_proce/datos_jacobianos_reales.csv,
Magíster_proce/cohort_20v20_procesado.csv y dataset_PLS_maestro.csv (Hippo_norm, referencia FreeSurfer).
Salida: results/parte1_jacobianos/estadistica_biomarcadores.md (solo valores agregados).

Uso:  python estadistica_biomarcadores.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(r"G:\Otros ordenadores\Mi PC\Barbara_Reyes")   # ver config/rutas_esperadas.md
SALIDA = Path(__file__).resolve().parents[2] / "results" / "parte1_jacobianos" / "estadistica_biomarcadores.md"
GRUPOS = ["Sano_Estable", "Progresion_CDR3"]
BIOMARCADORES = ["J_hipocampo_mediano", "Log_J_mediano", "Pct_Atrofia_J085"]


def comparar(d, var):
    a, b = d.loc[d.Grupo == GRUPOS[0], var].dropna(), d.loc[d.Grupo == GRUPOS[1], var].dropna()
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    r_rb = 1 - 2 * u / (len(a) * len(b))          # correlación biserial de rangos (tamaño de efecto)
    return f"| {var} | {a.mean():.4g} ± {a.std():.2g} | {b.mean():.4g} ± {b.std():.2g} | {u:.0f} | {p:.3f} | {r_rb:+.2f} |"


def main():
    qc = pd.read_csv(BASE / "qc_jacobianos_20v20.csv")
    bio = pd.read_csv(BASE / "Magíster_proce" / "datos_jacobianos_reales.csv").rename(columns={"subject": "OASISID"})
    coh = pd.read_csv(BASE / "Magíster_proce" / "cohort_20v20_procesado.csv")[["OASISID", "Dias_Intervalo"]]
    m = pd.read_csv(BASE / "dataset_PLS_maestro.csv")[["OASISID", "Hippo_norm"]]
    d = bio.merge(coh, on="OASISID", how="left").merge(m, on="OASISID", how="left")
    d["Anios_seguimiento"] = d["Dias_Intervalo"] / 365.25

    L = ["# Parte I — Resultados cuantitativos", "",
         f"N = {len(d)} ({(d.Grupo == GRUPOS[0]).sum()} Sano_Estable, {(d.Grupo == GRUPOS[1]).sum()} conversores "
         "(Progresion_CDR3)). Media ± DE; prueba U de Mann-Whitney bilateral; r_rb = correlación biserial de rangos "
         "(positiva = mayor en conversores).", "",
         "## Control de calidad de los Jacobianos", "",
         f"- Estado APROBADO: {int((qc.Estado_QC == 'APROBADO').sum())} de {len(qc)}",
         f"- Inversiones topológicas (J ≤ 0): {int(qc.Inversiones_Topologicas.sum())}",
         f"- J mínimo: {qc.J_Min.min():.3f} – {qc.J_Min.max():.3f} · J máximo: {qc.J_Max.min():.2f} – {qc.J_Max.max():.2f}",
         f"- J medio sobre el volumen con J > 0.1: {qc.J_Media.mean():.4f} ± {qc.J_Media.std():.1e} "
         "(≈ 1 en todos: el promedio incluye el fondo, donde el volumen total se conserva)", "",
         "## Biomarcadores Jacobianos y referencia FreeSurfer", "",
         "| Variable | Sano_Estable | Conversor | U | p | r_rb |", "|---|---|---|---|---|---|"]
    L += [comparar(d, v) for v in BIOMARCADORES + ["Hippo_norm", "Anios_seguimiento"]]
    L += ["", "## Correlación de Spearman con Hippo_norm (FreeSurfer) y con los años de seguimiento", "",
          "| Biomarcador | ρ con Hippo_norm | p | ρ con años de seguimiento | p |", "|---|---|---|---|---|"]
    for v in BIOMARCADORES:
        r1, p1 = stats.spearmanr(d[v], d["Hippo_norm"], nan_policy="omit")
        r2, p2 = stats.spearmanr(d[v], d["Anios_seguimiento"], nan_policy="omit")
        L.append(f"| {v} | {r1:+.2f} | {p1:.3f} | {r2:+.2f} | {p2:.3f} |")
    rho, _ = stats.spearmanr(d["J_hipocampo_mediano"], d["Log_J_mediano"])
    L += ["", f"Redundancia: ρ(J_hipocampo_mediano, Log_J_mediano) = {rho:.3f} "
          "(mediana(log J) = log(mediana J))."]
    QC_GRUPO = ["Pct_Atrofia_Severa_J0.85", "Pct_Expansion_J1.15", "Pct_Tejido_Estable"]
    L += ["", "## Distribución de J por grupo (tabla de QC)", "", "| Variable | Sano_Estable | Conversor | p |", "|---|---|---|---|"]
    for v in QC_GRUPO:
        a, b = qc.loc[qc.Grupo == GRUPOS[0], v], qc.loc[qc.Grupo == GRUPOS[1], v]
        L.append(f"| {v} | {a.mean():.2f} ± {a.std():.2f} | {b.mean():.2f} ± {b.std():.2f} | "
                 f"{stats.mannwhitneyu(a, b).pvalue:.3f} |")
    SALIDA.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    np.seterr(all="ignore")
    main()
