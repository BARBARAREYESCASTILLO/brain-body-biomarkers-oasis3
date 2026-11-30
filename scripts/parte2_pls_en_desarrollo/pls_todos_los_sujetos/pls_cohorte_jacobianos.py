"""PLS cerebro-cuerpo con TODOS los sujetos juntos (29, sin separar por grupo).

Análisis anterior de la Parte II, conservado como referencia. El análisis vigente es
../pls_farahani_por_grupo.py (un PLS por grupo, adaptado del código de Farahani, scores por sexo).
Orientación como Farahani et al. (2026):
    X (cerebro): los 3 biomarcadores de la Parte I: J_hipocampo_mediano, Log_J_mediano, Pct_Atrofia_J085
    Y (cuerpo):  Edad, BMI, MAP, APOE4_carrier, Hipertensión, Diabetes
Sin estratificar por sexo (Sano_Estable: 13 mujeres / 4 hombres).

Implementación PLS de correlación (z-score -> R = X'Y/(n-1) -> SVD), igual a
analisis_PLS_farahani/scripts/pls_analisis.py: 1000 permutaciones, 1000 bootstraps,
validación cruzada 80/20 (100 particiones) con su propia permutación.

Uso:  python pls_cohorte_jacobianos.py
Salida: results/parte2_pls_en_desarrollo/pls_todos_los_sujetos/ (figuras + resumen.md, sin datos por sujeto)
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BASE = Path(r"G:\Otros ordenadores\Mi PC\Barbara_Reyes")   # ver config/rutas_esperadas.md
CSV_COHORTE = BASE / "cohort_20v20.csv"
CSV_JACOBIANOS = BASE / "Magíster_proce" / "datos_jacobianos_reales.csv"
CSV_MAESTRO = BASE / "dataset_PLS_maestro.csv"
SALIDA = Path(__file__).resolve().parents[3] / "results" / "parte2_pls_en_desarrollo" / "pls_todos_los_sujetos"

X_VARS = {"J_hipocampo_mediano": "J mediano", "Log_J_mediano": "Log-J mediano", "Pct_Atrofia_J085": "% atrofia (J ≤ 0.85)"}
Y_VARS = {"Age": "Edad", "BMI": "BMI", "MAP": "Presión arterial media", "APOE4_carrier": "APOE ε4 portador",
          "Hypertension": "Hipertensión", "Diabetes": "Diabetes"}
GRUPOS = {"Sano_Estable": ("^", "Sano estable"), "Progresion_CDR3": ("s", "Progresión a CDR 3")}
N_PERM = N_BOOT = 1000
N_CV, N_CV_PERM = 100, 100
BSR_UMBRAL = 2.58


# ----------------------------------------------------------------------------- PLS
def zscore(a, media=None, sd=None):
    media = a.mean(0) if media is None else media
    sd = a.std(0, ddof=1) if sd is None else sd
    return (a - media) / np.where(sd == 0, 1, sd)


def corr_cols(a, b):
    return zscore(a).T @ zscore(b) / (len(a) - 1)


def svd_pls(xz, yz):
    u, s, vt = np.linalg.svd(xz.T @ yz / (len(xz) - 1), full_matrices=False)
    return u, s, vt.T


def alinear(v_ref, u, v):
    """Rotación de Procrustes de la solución remuestreada hacia la original."""
    a, _, bt = np.linalg.svd(v.T @ v_ref, full_matrices=False)
    rot = a @ bt
    return u @ rot, v @ rot


def pls(x, y, semilla=0):
    rng = np.random.default_rng(semilla)
    xz, yz = zscore(x), zscore(y)
    u, s, v = svd_pls(xz, yz)
    k, n = len(s), len(xz)
    # Signo: la carga Y de mayor magnitud queda positiva en cada LV
    y_load = corr_cols(y, xz @ u)
    signo = np.sign(y_load[np.abs(y_load).argmax(0), np.arange(k)])
    u, v = u * signo, v * signo
    xs, ys = xz @ u, yz @ v
    r = dict(u=u, v=v, s=s, var_exp=s ** 2 / (s ** 2).sum(), x_scores=xs, y_scores=ys,
             y_load=corr_cols(y, xs), x_load=corr_cols(x, ys),
             r_scores=np.array([stats.pearsonr(xs[:, i], ys[:, i])[0] for i in range(k)]))

    s_perm = np.array([svd_pls(xz[rng.permutation(n)], yz)[1] for _ in range(N_PERM)])
    r["p_perm"] = ((s_perm >= s).sum(0) + 1) / (N_PERM + 1)

    yl_b, xl_b, u_b = np.empty((N_BOOT,) + r["y_load"].shape), np.empty((N_BOOT,) + r["x_load"].shape), np.empty((N_BOOT,) + u.shape)
    for i in range(N_BOOT):
        idx = rng.integers(0, n, n)
        xb, yb = zscore(x[idx]), zscore(y[idx])
        ub, _, vb = svd_pls(xb, yb)
        ub, vb = alinear(v, ub, vb)
        u_b[i], yl_b[i], xl_b[i] = ub, corr_cols(y[idx], xb @ ub), corr_cols(x[idx], yb @ vb)
    r["y_ci"] = np.percentile(yl_b, [2.5, 97.5], axis=0)
    r["x_ci"] = np.percentile(xl_b, [2.5, 97.5], axis=0)
    r["x_bsr"] = u / u_b.std(0, ddof=1)

    def cv_corr(xa, ya, g):
        rs = np.empty((N_CV, k))
        for j in range(N_CV):
            idx = g.permutation(n)
            tr, te = idx[: int(0.8 * n)], idx[int(0.8 * n):]
            mx, sx, my, sy = xa[tr].mean(0), xa[tr].std(0, ddof=1), ya[tr].mean(0), ya[tr].std(0, ddof=1)
            ut, _, vt = svd_pls(zscore(xa[tr], mx, sx), zscore(ya[tr], my, sy))
            ut, vt = alinear(v, ut, vt)
            a, b = zscore(xa[te], mx, sx) @ ut, zscore(ya[te], my, sy) @ vt
            rs[j] = [np.corrcoef(a[:, c], b[:, c])[0, 1] for c in range(k)]
        return np.nanmean(rs, 0)

    r["r_cv"] = cv_corr(x, y, np.random.default_rng(semilla + 1))
    nulo = np.array([cv_corr(x[rng.permutation(n)], y, np.random.default_rng(semilla + 2 + i)) for i in range(N_CV_PERM)])
    r["p_cv"] = ((nulo >= r["r_cv"]).sum(0) + 1) / (N_CV_PERM + 1)
    return r


# ----------------------------------------------------------------------------- datos
def cargar():
    c = pd.read_csv(CSV_COHORTE)[["OASISID", "Grupo"]]
    j = pd.read_csv(CSV_JACOBIANOS).rename(columns={"subject": "OASISID"}).drop(columns="Grupo")
    m = pd.read_csv(CSV_MAESTRO)
    d = c.merge(j, on="OASISID").merge(m, on="OASISID", how="left")
    d["Sexo"] = d["Gender"].map({1: "Hombre", 2: "Mujer"})
    return d.dropna(subset=list(X_VARS) + list(Y_VARS)).reset_index(drop=True)


# ----------------------------------------------------------------------------- figuras
def fig_cargas(r, lv, n):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw={"width_ratios": [1, 1.4]})
    bloques = [("Cerebro (X): corr. con score corporal", X_VARS, r["x_load"][:, lv], r["x_ci"][:, :, lv],
                np.abs(r["x_bsr"][:, lv]) > BSR_UMBRAL),
               ("Cuerpo (Y): corr. con score cerebral", Y_VARS, r["y_load"][:, lv], r["y_ci"][:, :, lv], None)]
    for ax, (tit, nombres, carga, ci, estable) in zip(axes, bloques):
        if estable is None:
            estable = (ci[0] > 0) | (ci[1] < 0)
        orden = np.argsort(np.abs(carga))
        pos = np.arange(len(carga))
        ax.barh(pos, carga[orden], color=np.where(estable[orden], "#333333", "#bbbbbb"),
                xerr=[carga[orden] - ci[0][orden], ci[1][orden] - carga[orden]], error_kw=dict(lw=0.8, capsize=3))
        ax.set_yticks(pos, [list(nombres.values())[i] for i in orden])
        ax.axvline(0, color="k", lw=0.8)
        ax.set_xlim(-1.05, 1.05)
        ax.set_title(tit, fontsize=10)
        ax.grid(axis="x", alpha=0.3, ls=":")
    fig.suptitle(f"LV{lv + 1} — {100 * r['var_exp'][lv]:.1f} % cov · p perm = {r['p_perm'][lv]:.3f} · "
                 f"r = {r['r_scores'][lv]:.2f} · r CV = {r['r_cv'][lv]:.2f} (p = {r['p_cv'][lv]:.3f}) · N = {n}\n"
                 "Oscuro = estable (X: |BSR| > 2.58; Y: IC 95 % no cruza 0) · Claro = no estable · Barras = IC 95 % bootstrap",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(SALIDA / f"LV{lv + 1}_cargas.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def fig_scores(r, d, lv):
    fig, ax = plt.subplots(figsize=(7, 5.8))
    norm = plt.Normalize(d["Age"].min(), d["Age"].max())
    sc = None
    for g, (marca, etiqueta) in GRUPOS.items():
        m = (d["Grupo"] == g).to_numpy()
        sc = ax.scatter(r["x_scores"][m, lv], r["y_scores"][m, lv], c=d.loc[m, "Age"], cmap="coolwarm", norm=norm,
                        marker=marca, s=90, edgecolor="k", linewidth=0.6, alpha=0.85)
        ax.scatter([], [], marker=marca, color="0.6", edgecolor="k", s=70, label=etiqueta)
    z = np.polyfit(r["x_scores"][:, lv], r["y_scores"][:, lv], 1)
    xl = np.linspace(r["x_scores"][:, lv].min(), r["x_scores"][:, lv].max(), 50)
    ax.plot(xl, np.polyval(z, xl), "k-", alpha=0.4, lw=2)
    fig.colorbar(sc, ax=ax, label="Edad (años)")
    ax.set_xlabel("Brain score (X)")
    ax.set_ylabel("Body score (Y)")
    ax.set_title(f"LV{lv + 1} — scores (r = {r['r_scores'][lv]:.2f})", fontsize=11)
    ax.legend(title="Grupo", loc="upper left", fontsize=9)
    ax.grid(alpha=0.3, ls=":")
    fig.tight_layout()
    fig.savefig(SALIDA / f"LV{lv + 1}_scores.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------- resumen
def resumen(r, d):
    n, k = len(d), len(r["s"])
    L = ["# PLS cerebro–cuerpo en la cohorte de Jacobianos — RESULTADO PRELIMINAR", "",
         "> 🚧 Parte II en desarrollo. N pequeño: interpretar con cautela. Sin datos por sujeto.", "",
         f"- N = {n} ({(d.Grupo == 'Sano_Estable').sum()} Sano_Estable, {(d.Grupo == 'Progresion_CDR3').sum()} Progresion_CDR3; "
         f"{(d.Sexo == 'Mujer').sum()} mujeres, {(d.Sexo == 'Hombre').sum()} hombres)",
         f"- X (cerebro): {', '.join(X_VARS)}", f"- Y (cuerpo): {', '.join(Y_VARS)}",
         f"- {N_PERM} permutaciones, {N_BOOT} bootstraps, CV 80/20 × {N_CV} (p con {N_CV_PERM} permutaciones)", "",
         "## Variables latentes", "", "| LV | % cov | p perm | r scores | r CV | p CV |", "|---|---|---|---|---|---|"]
    for i in range(k):
        L.append(f"| LV{i + 1} | {100 * r['var_exp'][i]:.1f} | {r['p_perm'][i]:.3f} | {r['r_scores'][i]:.2f} | "
                 f"{r['r_cv'][i]:.2f} | {r['p_cv'][i]:.3f} |")
    for i in range(k):
        L += ["", f"## Cargas LV{i + 1}", "", "| Bloque | Variable | Carga | IC 95 % | Estable |", "|---|---|---|---|---|"]
        for j, v in enumerate(X_VARS):
            est = abs(r["x_bsr"][j, i]) > BSR_UMBRAL
            L.append(f"| X | {v} | {r['x_load'][j, i]:+.2f} | [{r['x_ci'][0, j, i]:+.2f}, {r['x_ci'][1, j, i]:+.2f}] | "
                     f"{'sí' if est else 'no'} (BSR {r['x_bsr'][j, i]:+.1f}) |")
        for j, v in enumerate(Y_VARS):
            lo, hi = r["y_ci"][0, j, i], r["y_ci"][1, j, i]
            L.append(f"| Y | {v} | {r['y_load'][j, i]:+.2f} | [{lo:+.2f}, {hi:+.2f}] | {'sí' if lo > 0 or hi < 0 else 'no'} |")
    L += ["", "## Descriptivos por grupo (media ± DE)", "", "| Variable | Sano_Estable | Progresion_CDR3 | Mann-Whitney p |",
          "|---|---|---|---|"]
    for v in list(X_VARS) + list(Y_VARS):
        a, b = d.loc[d.Grupo == "Sano_Estable", v], d.loc[d.Grupo == "Progresion_CDR3", v]
        p = stats.mannwhitneyu(a, b).pvalue
        L.append(f"| {v} | {a.mean():.3g} ± {a.std():.2g} | {b.mean():.3g} ± {b.std():.2g} | {p:.3f} |")
    (SALIDA / "resumen.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    return "\n".join(L)


def main():
    SALIDA.mkdir(parents=True, exist_ok=True)
    d = cargar()
    x, y = d[list(X_VARS)].to_numpy(float), d[list(Y_VARS)].to_numpy(float)
    r = pls(x, y)
    for lv in range(len(r["s"])):
        fig_cargas(r, lv, len(d))
        fig_scores(r, d, lv)
    print(resumen(r, d))


if __name__ == "__main__":
    main()
