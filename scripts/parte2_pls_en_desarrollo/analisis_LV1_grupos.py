import warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = pd.read_excel("PLS_OASIS_ModeloC.xlsx", sheet_name="Scores")
S = S.rename(columns={"X_score_LV1": "LV1_Xscore", "Y_score_LV1": "LV1_Yscore"})
G = ["CN", "MCI", "Dementia"]
S = S[S.Grupo_Cognitivo.isin(G)]
col = {"CN": "#4c78a8", "MCI": "#f2a541", "Dementia": "#d62728"}

for var in ["LV1_Xscore", "LV1_Yscore"]:
    data = [S.loc[S.Grupo_Cognitivo == g, var].values for g in G]
    for kind in ["Boxplot", "Violinplot"]:
        fig, ax = plt.subplots(figsize=(5, 4.5))
        if kind == "Boxplot":
            bp = ax.boxplot(data, tick_labels=G, patch_artist=True, showfliers=True, flierprops={"markersize": 2})
            for p, g in zip(bp["boxes"], G):
                p.set_facecolor(col[g]); p.set_alpha(0.7)
            for m in bp["medians"]:
                m.set_color("black")
        else:
            vp = ax.violinplot(data, showmedians=True, showextrema=False)
            for b, g in zip(vp["bodies"], G):
                b.set_facecolor(col[g]); b.set_alpha(0.7)
            vp["cmedians"].set_color("black")
            ax.set_xticks(range(1, 4)); ax.set_xticklabels(G)
        ax.axhline(0, color="grey", lw=0.6, ls="--")
        ax.set_ylabel(var); ax.set_title(f"{var} por grupo cognitivo ({kind.lower()})")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        fig.tight_layout()
        for ext in ("svg", "png"):
            fig.savefig(f"LV1_{var.split('_')[1]}_{kind}.{ext}", dpi=200)
        plt.close(fig)

summ = S.groupby("Grupo_Cognitivo").agg(N=("OASISID", "size"),
    LV1_Xscore_media=("LV1_Xscore", "mean"), LV1_Xscore_DE=("LV1_Xscore", "std"),
    LV1_Yscore_media=("LV1_Yscore", "mean"), LV1_Yscore_DE=("LV1_Yscore", "std")).reindex(G).round(4)
summ.reset_index().rename(columns={"Grupo_Cognitivo": "Grupo"}).to_csv("resumen_LV1_grupos.csv", index=False)

x = [S.loc[S.Grupo_Cognitivo == g, "LV1_Xscore"].values for g in G]
F, pF = stats.f_oneway(*x)
H, pH = stats.kruskal(*x)
L = ["Estadisticas LV1_Xscore por grupo cognitivo (PLS Modelo C, scores existentes)", f"N total = {len(S)}", "",
     summ.to_string(), "",
     f"ANOVA one-way: F = {F:.4f}, p = {pF:.3e}",
     f"Kruskal-Wallis: H = {H:.4f}, p = {pH:.3e}", ""]
if pF < 0.05:
    t = pairwise_tukeyhsd(S.LV1_Xscore, S.Grupo_Cognitivo)
    L += ["Post-hoc Tukey HSD (alpha=0.05):", str(t.summary()), ""]
if pH < 0.05:
    import scikit_posthocs as sp
    d = sp.posthoc_dunn(S, val_col="LV1_Xscore", group_col="Grupo_Cognitivo", p_adjust="bonferroni").loc[G, G]
    L += ["Post-hoc Dunn (ajuste Bonferroni), p-values:", d.to_string(float_format=lambda v: f"{v:.3e}"), ""]
open("estadisticas_LV1_grupos.txt", "w", encoding="utf-8").write("\n".join(L))
print("\n".join(L))
