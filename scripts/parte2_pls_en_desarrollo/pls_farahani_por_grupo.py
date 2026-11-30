"""PLS cerebro-cuerpo POR GRUPO (sanos estables / conversores), scores evaluados por sexo.

Adaptado de code12_HCPA_PLS.py (Farahani et al., 2026, "Aging and metabolism contribute separately to
brain-body health"). Se mantiene su estructura: z-score -> behavioral_pls (pyls) con permutaciones de sujetos
("spins") y bootstrap -> PLS invertido (Y, X) para los IC de las cargas cerebrales -> gráficos de scores y
de cargas -> Excel de resultados. Cambios respecto al original:
  - El bucle por sexo (sex_label) pasa a ser un bucle por GRUPO; el sexo se usa para evaluar los scores.
  - X (cerebro) = Log_J_mediano, Pct_Atrofia_J085 (Parte I). J_hipocampo_mediano se excluye: es la misma
    variable que Log_J_mediano (mediana(log J) = log(mediana J)).
  - Y (cuerpo) = Edad, BMI, MAP, APOE4_carrier, Hipertensión, Diabetes.
  - Sin mapas cerebrales ni parcelaciones (X son 2 biomarcadores globales).
  - Bootstrap con remuestreos propios que descartan los que dejan una variable constante (binarias raras),
    como en run_PLS_sistemico_cerebral.py.
  - Signo de cada LV: la carga Y de mayor magnitud queda positiva (Farahani multiplicaba por -1 a mano).

Requiere pyls de netneurolab (https://github.com/netneurolab/pypyls), además de numpy, scipy, pandas,
matplotlib, seaborn y openpyxl.

Uso:  python pls_farahani_por_grupo.py
Salida: results/parte2_pls_en_desarrollo/pls_por_grupo/<grupo>/ (figuras + resumen.md; el Excel con scores
        individuales queda local, no se versiona)
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, pearsonr, spearmanr, zscore

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import seaborn as sns  # noqa: E402

np.row_stack = np.vstack  # pyls usa np.row_stack, eliminado en NumPy >= 2.4 (es el mismo vstack)
from pyls import behavioral_pls  # noqa: E402

#------------------------------------------------------------------------------
# Rutas y variables
#------------------------------------------------------------------------------

BASE = Path(r"G:\Otros ordenadores\Mi PC\Barbara_Reyes")   # ver config/rutas_esperadas.md
SALIDA = Path(__file__).resolve().parents[2] / "results" / "parte2_pls_en_desarrollo" / "pls_por_grupo"

X_VARS = {"Log_J_mediano": "Log-J mediano", "Pct_Atrofia_J085": "% atrofia (J ≤ 0.85)"}
Y_VARS = {"Age": "Edad", "BMI": "BMI", "MAP": "Presión arterial media", "APOE4_carrier": "APOE ε4 portador",
          "Hypertension": "Hipertensión", "Diabetes": "Diabetes"}
GRUPOS = {"Sano_Estable": "Sanos estables", "Progresion_CDR3": "Conversores"}
SEXO = {2: "Mujer", 1: "Hombre"}
COLOR_SEXO = {"Mujer": "#c2185b", "Hombre": "#1565c0"}
NSPINS = 1000          # n_perm y n_boot, como en Farahani
N_LV = 2               # con 2 variables en X hay 2 variables latentes

cmap = plt.get_cmap("coolwarm")
colors = cmap(np.linspace(0, 1, 100))

#------------------------------------------------------------------------------
# Datos
#------------------------------------------------------------------------------

def cargar():
    c = pd.read_csv(BASE / "cohort_20v20.csv")[["OASISID", "Grupo"]]
    j = pd.read_csv(BASE / "Magíster_proce" / "datos_jacobianos_reales.csv").rename(columns={"subject": "OASISID"})
    m = pd.read_csv(BASE / "dataset_PLS_maestro.csv")
    d = c.merge(j.drop(columns="Grupo"), on="OASISID").merge(m, on="OASISID", how="left")
    d["Sexo"] = d["Gender"].map(SEXO)
    # Imputación por mediana, como en Farahani (en esta cohorte no hay faltantes)
    for v in list(X_VARS) + list(Y_VARS):
        d[v] = d.groupby("Grupo")[v].transform(lambda s: s.fillna(s.median()))
    return d


def bootsamples_validos(X, Y, n_boot, seed=0):
    """Remuestreos con reemplazo; se descartan los que dejan alguna columna constante."""
    rng = np.random.RandomState(seed)
    n, out = len(X), []
    while len(out) < n_boot:
        idx = rng.randint(0, n, n)
        if (X[idx].std(0) > 0).all() and (Y[idx].std(0) > 0).all():
            out.append(idx)
    return np.array(out).T


def voltear(res, lv):
    """Invierte el signo de una LV (scores, pesos, cargas e IC)."""
    for k in ("x_scores", "y_scores", "x_weights", "y_weights", "y_loadings"):
        res[k][:, lv] = -res[k][:, lv]
    ci = res["bootres"]["y_loadings_ci"]
    ci[:, lv, :] = -ci[:, lv, ::-1]

#------------------------------------------------------------------------------
# PLS analysis - main (un PLS por grupo)
#------------------------------------------------------------------------------

def correr_pls(s):
    X = zscore(s[list(X_VARS)].to_numpy(float), axis=0, ddof=1)
    Y = zscore(s[list(Y_VARS)].to_numpy(float), axis=0, ddof=1)
    n = len(X)
    spins = np.array([np.random.default_rng(i).permutation(n) for i in range(NSPINS)]).T
    boots = bootsamples_validos(X, Y, NSPINS)
    pls_result = behavioral_pls(X, Y, n_boot=NSPINS, n_perm=NSPINS, permsamples=spins, permindices=True,
                                bootsamples=boots, test_split=0, seed=0, verbose=False)
    for lv in range(N_LV):
        yl = pls_result["y_loadings"][:, lv]
        if yl[np.argmax(np.abs(yl))] < 0:
            voltear(pls_result, lv)

    # Flip X and Y in PLS to get x-loading confidence intervals (igual que Farahani)
    xload = behavioral_pls(Y, X, n_boot=NSPINS, n_perm=0, bootsamples=boots, test_split=0, seed=0, verbose=False)
    for lv in range(N_LV):
        if np.corrcoef(xload["x_scores"][:, lv], pls_result["y_scores"][:, lv])[0, 1] < 0:
            voltear(xload, lv)
    return pls_result, xload

#------------------------------------------------------------------------------
# Figuras
#------------------------------------------------------------------------------

def plot_varexp(res, titulo, carpeta):
    plt.figure(figsize=(4, 4))
    plt.scatter(range(1, len(res.varexp) + 1), res.varexp, color="gray")
    for i, (v, p) in enumerate(zip(res.varexp, res.permres.pvals), 1):
        plt.annotate(f"p = {p:.3f}", (i, v), textcoords="offset points", xytext=(6, 4), fontsize=9)
    plt.xticks(range(1, len(res.varexp) + 1))
    plt.xlabel("Latent variables")
    plt.ylabel("Variance Explained")
    plt.title(titulo)
    plt.tight_layout()
    plt.savefig(carpeta / "varianza_explicada.png", dpi=200)
    plt.close()


def plot_scores_por_sexo(lv, res, s, titulo, carpeta):
    """plot_scores_and_correlations de Farahani, con los puntos coloreados por sexo, más la comparación
    de los scores entre mujeres y hombres."""
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.3), gridspec_kw={"width_ratios": [2, 1, 1]})
    ax = axes[0]
    sns.regplot(x=res["x_scores"][:, lv], y=res["y_scores"][:, lv], scatter=False, color="gray", ax=ax)
    for sexo, col in COLOR_SEXO.items():
        m = (s["Sexo"] == sexo).to_numpy()
        ax.scatter(res["x_scores"][m, lv], res["y_scores"][m, lv], s=60, color=col, edgecolor="black",
                   linewidth=0.5, label=f"{sexo} (n = {m.sum()})")
    rho = spearmanr(res["x_scores"][:, lv], res["y_scores"][:, lv]).correlation
    r = pearsonr(res["x_scores"][:, lv], res["y_scores"][:, lv])[0]
    ax.set_xlabel("X scores (cerebro)")
    ax.set_ylabel("Y scores (cuerpo)")
    ax.set_title(f"Latent Variable {lv + 1} · r = {r:.2f}, ρ = {rho:.2f}")
    ax.legend(fontsize=9)
    for ax, clave, nombre in ((axes[1], "x_scores", "X scores (cerebro)"), (axes[2], "y_scores", "Y scores (cuerpo)")):
        datos = [res[clave][(s["Sexo"] == sx).to_numpy(), lv] for sx in COLOR_SEXO]
        bp = ax.boxplot(datos, tick_labels=list(COLOR_SEXO), patch_artist=True, widths=0.5, showfliers=False)
        for caja, col in zip(bp["boxes"], COLOR_SEXO.values()):
            caja.set_facecolor(col)
            caja.set_alpha(0.35)
        for i, (vals, col) in enumerate(zip(datos, COLOR_SEXO.values()), 1):
            ax.scatter(np.full(len(vals), i) + np.random.default_rng(0).uniform(-0.08, 0.08, len(vals)), vals,
                       color=col, edgecolor="black", linewidth=0.5, s=30, zorder=3)
        p = mannwhitneyu(*datos).pvalue if all(len(v) > 0 for v in datos) else np.nan
        ax.set_title(f"{nombre}\nMann–Whitney p = {p:.3f}", fontsize=10)
    fig.suptitle(titulo, fontsize=11)
    fig.tight_layout()
    fig.savefig(carpeta / f"LV{lv + 1}_scores_por_sexo.png", dpi=200)
    plt.close(fig)


def plot_loading_bar(lv, valores, ci, nombres, titulo, xlabel, archivo):
    """plot_loading_bar de Farahani: barras ordenadas, IC bootstrap; significativo = IC no cruza 0.
    Cambio: la barra de error muestra el IC real (asimétrico) en vez de su media amplitud centrada en la carga."""
    err = np.vstack([valores - ci[:, 0], ci[:, 1] - valores])
    significance = (ci[:, 1] * ci[:, 0]) > 0
    orden = np.argsort(valores)
    plt.figure(figsize=(6, 0.55 * len(valores) + 1.5))
    bars = plt.barh(np.array(nombres)[orden], valores[orden], xerr=err[:, orden],
                    color=[colors[90] if sig else "gray" for sig in significance[orden]])
    for bar, sig in zip(bars, significance[orden]):
        if sig:
            bar.set_linewidth(1.5)
            bar.set_edgecolor("black")
    plt.axvline(0, color="black", lw=0.8)
    plt.xlim(-1.05, 1.05)
    plt.xlabel(xlabel)
    plt.title(f"{titulo}\nLatent Variable {lv + 1} Loadings (rojo = IC 95 % no cruza 0)", fontsize=10)
    plt.tight_layout()
    plt.savefig(archivo, dpi=200)
    plt.close()

#------------------------------------------------------------------------------
# Resumen y Excel
#------------------------------------------------------------------------------

def guardar(res, xload, s, grupo, carpeta):
    with pd.ExcelWriter(carpeta / f"PLS_{grupo}.xlsx", engine="openpyxl") as writer:
        pd.DataFrame({"LV": np.arange(1, len(res.varexp) + 1), "Variance_explained": res.varexp,
                      "Permutation_p_value": res.permres.pvals}).to_excel(writer, sheet_name="PLS_variance", index=False)
        sc = pd.DataFrame({"Sexo": s["Sexo"].to_numpy()})
        for lv in range(N_LV):
            sc[f"X_score_LV{lv + 1}"] = res["x_scores"][:, lv]
            sc[f"Y_score_LV{lv + 1}"] = res["y_scores"][:, lv]
        sc.to_excel(writer, sheet_name="PLS_individual_scores", index=False)
        for lv in range(N_LV):
            ci = res["bootres"]["y_loadings_ci"][:, lv]
            pd.DataFrame({"Clinical_measure": list(Y_VARS), "Y_loading": res["y_loadings"][:, lv], "CI_lower": ci[:, 0],
                          "CI_upper": ci[:, 1], "Significant": ci[:, 0] * ci[:, 1] > 0}).to_excel(
                writer, sheet_name=f"Clinical_loadings_LV{lv + 1}", index=False)
            cix = xload["bootres"]["y_loadings_ci"][:, lv]
            pd.DataFrame({"Brain_feature": list(X_VARS), "X_loading": xload["y_loadings"][:, lv], "CI_lower": cix[:, 0],
                          "CI_upper": cix[:, 1], "Significant": cix[:, 0] * cix[:, 1] > 0}).to_excel(
                writer, sheet_name=f"Brain_loadings_LV{lv + 1}", index=False)


def resumen(res, xload, s, grupo):
    n_m, n_h = (s.Sexo == "Mujer").sum(), (s.Sexo == "Hombre").sum()
    L = [f"## {GRUPOS[grupo]} (n = {len(s)}: {n_m} mujeres, {n_h} hombres)", "",
         "| LV | % varianza | p perm | r (Pearson) | ρ (Spearman) |", "|---|---|---|---|---|"]
    for lv in range(N_LV):
        r = pearsonr(res["x_scores"][:, lv], res["y_scores"][:, lv])[0]
        rho = spearmanr(res["x_scores"][:, lv], res["y_scores"][:, lv]).correlation
        L.append(f"| LV{lv + 1} | {100 * res.varexp[lv]:.1f} | {res.permres.pvals[lv]:.3f} | {r:.2f} | {rho:.2f} |")
    for lv in range(N_LV):
        L += ["", f"**LV{lv + 1} — cargas** (IC 95 % bootstrap; * = no cruza 0)", "", "| Bloque | Variable | Carga | IC 95 % |",
              "|---|---|---|---|"]
        for blk, nombres, carga, ci in (("X", X_VARS, xload["y_loadings"][:, lv], xload["bootres"]["y_loadings_ci"][:, lv]),
                                        ("Y", Y_VARS, res["y_loadings"][:, lv], res["bootres"]["y_loadings_ci"][:, lv])):
            for v, c, (lo, hi) in zip(nombres, carga, ci):
                L.append(f"| {blk} | {v} | {c:+.2f}{' *' if lo * hi > 0 else ''} | [{lo:+.2f}, {hi:+.2f}] |")
        L += ["", f"**LV{lv + 1} — scores por sexo** (Mann–Whitney)", "", "| Score | Mujeres | Hombres | p |", "|---|---|---|---|"]
        for clave, nombre in (("x_scores", "Cerebro (X)"), ("y_scores", "Cuerpo (Y)")):
            a, b = res[clave][(s.Sexo == "Mujer").to_numpy(), lv], res[clave][(s.Sexo == "Hombre").to_numpy(), lv]
            L.append(f"| {nombre} | {a.mean():+.2f} ± {a.std(ddof=1):.2f} | {b.mean():+.2f} ± {b.std(ddof=1):.2f} | "
                     f"{mannwhitneyu(a, b).pvalue:.3f} |")
    return L


def main():
    d = cargar()
    L = ["# PLS cerebro–cuerpo por grupo (adaptación de Farahani et al.) — RESULTADO PRELIMINAR", "",
         "> Parte II en desarrollo. N pequeño por grupo: interpretar con cautela. Sin datos por sujeto.", "",
         f"- X (cerebro): {', '.join(X_VARS)} · Y (cuerpo): {', '.join(Y_VARS)}",
         f"- pyls `behavioral_pls`: {NSPINS} permutaciones de sujetos, {NSPINS} bootstraps (sin remuestreos con "
         "columnas constantes), seed 0. Cargas X con IC desde el PLS invertido (Y, X), como en Farahani.", ""]
    for grupo, titulo in GRUPOS.items():
        s = d[d.Grupo == grupo].reset_index(drop=True)
        carpeta = SALIDA / grupo
        carpeta.mkdir(parents=True, exist_ok=True)
        res, xload = correr_pls(s)
        plot_varexp(res, f"{titulo} (n = {len(s)})", carpeta)
        for lv in range(N_LV):
            plot_scores_por_sexo(lv, res, s, f"{titulo} (n = {len(s)}) — LV{lv + 1}", carpeta)
            plot_loading_bar(lv, res["y_loadings"][:, lv], res["bootres"]["y_loadings_ci"][:, lv], list(Y_VARS.values()),
                             f"{titulo} — cuerpo (Y)", "y-loading", carpeta / f"LV{lv + 1}_cargas_cuerpo.png")
            plot_loading_bar(lv, xload["y_loadings"][:, lv], xload["bootres"]["y_loadings_ci"][:, lv], list(X_VARS.values()),
                             f"{titulo} — cerebro (X)", "x-loading", carpeta / f"LV{lv + 1}_cargas_cerebro.png")
        guardar(res, xload, s, grupo, carpeta)
        L += resumen(res, xload, s, grupo) + [""]
    (SALIDA / "resumen.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
