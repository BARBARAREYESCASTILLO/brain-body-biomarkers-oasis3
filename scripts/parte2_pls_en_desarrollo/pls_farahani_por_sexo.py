"""PLS cerebro-cuerpo POR SEXO, como en Farahani et al. (2026), con la figura de scores de la LV1 (su Fig. 1c).

Un PLS para hombres (n = 11) y otro para mujeres (n = 18), con sanos estables y conversores juntos.
Misma preparación e inferencia que pls_farahani_por_grupo.py (de donde se importan las funciones):
X (cerebro) = Log_J_mediano, Pct_Atrofia_J085; Y (cuerpo) = Edad, BMI, MAP, APOE4, Hipertensión, Diabetes;
1000 permutaciones de sujetos y 1000 bootstraps con pyls.behavioral_pls.

Figura: brain score vs biomarker score de la LV1, un panel por sexo, color = edad (escala común),
marcador = grupo (triángulo = sano estable, cuadrado = conversor). Como en Farahani, * = p de permutación
de la LV < 0.05.

Uso:  python pls_farahani_por_sexo.py
Salida: results/parte2_pls_en_desarrollo/pls_por_sexo/ (LV1_scores_por_sexo.png + resumen.md)
"""
from pathlib import Path

import matplotlib
import numpy as np
from scipy.stats import pearsonr

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from pls_farahani_por_grupo import X_VARS, Y_VARS, cargar, correr_pls  # noqa: E402

SALIDA = Path(__file__).resolve().parents[2] / "results" / "parte2_pls_en_desarrollo" / "pls_por_sexo"
SEXOS = {"Hombre": ("Hombres", "#1f5fa8"), "Mujer": ("Mujeres", "#c0392b")}   # color del marco, como Farahani
MARCA = {"Sano_Estable": ("^", "Sano estable"), "Progresion_CDR3": ("s", "Conversor")}


def main():
    SALIDA.mkdir(parents=True, exist_ok=True)
    d = cargar()
    norm = plt.Normalize(d["Age"].min(), d["Age"].max())
    fig, axes = plt.subplots(2, 1, figsize=(5.2, 9))
    L = ["# PLS cerebro–cuerpo por sexo (como Farahani et al.) — RESULTADO PRELIMINAR", "",
         f"- X: {', '.join(X_VARS)} · Y: {', '.join(Y_VARS)}",
         "- pyls `behavioral_pls`, 1000 permutaciones y 1000 bootstraps; sanos y conversores juntos en cada sexo.", ""]
    sc = None
    for ax, (sexo, (titulo, color_marco)) in zip(axes, SEXOS.items()):
        s = d[d.Sexo == sexo].reset_index(drop=True)
        res, xload = correr_pls(s)
        x, y = res["x_scores"][:, 0], res["y_scores"][:, 0]
        for grupo, (marca, etiqueta) in MARCA.items():
            m = (s.Grupo == grupo).to_numpy()
            sc = ax.scatter(x[m], y[m], c=s.loc[m, "Age"], cmap="coolwarm", norm=norm, marker=marca, s=70,
                            edgecolor="black", linewidth=0.5, label=f"{etiqueta} (n = {m.sum()})")
        z = np.polyfit(x, y, 1)
        xl = np.linspace(x.min(), x.max(), 50)
        ax.plot(xl, np.polyval(z, xl), color="black", lw=1)
        r = pearsonr(x, y)[0]
        p = res.permres.pvals[0]
        ax.text(0.97, 0.05, f"r = {r:.2f}{'*' if p < 0.05 else ''}\n(p perm = {p:.3f})", transform=ax.transAxes,
                ha="right", va="bottom",
                fontsize=11, style="italic")
        ax.set_xlabel("brain score")
        ax.set_ylabel("biomarker score")
        ax.text(0.02, 0.97, titulo, transform=ax.transAxes, ha="left", va="top", fontsize=12, color=color_marco,
                fontweight="bold")
        for lado in ("left", "bottom"):
            ax.spines[lado].set_color(color_marco)
        for lado in ("top", "right"):
            ax.spines[lado].set_visible(False)
        proxies = [Line2D([], [], marker=mk, ls="", color="0.75", markeredgecolor="black", markersize=7,
                          label=f"{et} (n = {(s.Grupo == g).sum()})") for g, (mk, et) in MARCA.items()]
        ax.legend(handles=proxies, loc="upper left", bbox_to_anchor=(0.0, 0.9), fontsize=8, frameon=False)

        L += [f"## {titulo} (n = {len(s)}: {(s.Grupo == 'Sano_Estable').sum()} sanos, "
              f"{(s.Grupo == 'Progresion_CDR3').sum()} conversores)", "",
              "| LV | % varianza | p perm | r |", "|---|---|---|---|"]
        for lv in range(len(res.varexp)):
            L.append(f"| LV{lv + 1} | {100 * res.varexp[lv]:.1f} | {res.permres.pvals[lv]:.3f} | "
                     f"{pearsonr(res['x_scores'][:, lv], res['y_scores'][:, lv])[0]:.2f} |")
        L += ["", "**Cargas LV1** (IC 95 % bootstrap; * = no cruza 0)", "", "| Bloque | Variable | Carga | IC 95 % |",
              "|---|---|---|---|"]
        for blk, nombres, carga, ci in (("X", X_VARS, xload["y_loadings"][:, 0], xload["bootres"]["y_loadings_ci"][:, 0]),
                                        ("Y", Y_VARS, res["y_loadings"][:, 0], res["bootres"]["y_loadings_ci"][:, 0])):
            for v, c, (lo, hi) in zip(nombres, carga, ci):
                L.append(f"| {blk} | {v} | {c:+.2f}{' *' if lo * hi > 0 else ''} | [{lo:+.2f}, {hi:+.2f}] |")
        L.append("")

    fig.suptitle("LV1 — brain and biomarker scores", fontsize=12)
    cax = fig.add_axes([0.25, 0.075, 0.5, 0.015])
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_ticks([norm.vmin, norm.vmax])
    cb.set_ticklabels([f"{norm.vmin:.0f}", f"{norm.vmax:.0f}"])
    cb.set_label("Edad (años)")
    fig.text(0.5, 0.005, "* p de permutación < 0.05", ha="center", va="bottom", fontsize=9)
    fig.tight_layout(rect=(0, 0.11, 1, 0.98))
    fig.savefig(SALIDA / "LV1_scores_por_sexo.png", dpi=250)
    plt.close(fig)
    (SALIDA / "resumen.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
