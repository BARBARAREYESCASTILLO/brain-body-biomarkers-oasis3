"""Behavioral PLS (pyls) LV1: X = variables sistemicas, Y = biomarcadores cerebrales, por grupo (CN, MCI) x sexo.
Caso 1: X = BMI, MAP, APOE4_carrier            ; Y = Hippo_norm, Centiloid
Caso 2: X = BMI, MAP, APOE4_carrier, Hypertension, Diabetes ; Y = Hippo_norm, Centiloid
Hypertension/Diabetes provienen de dataset_PLS_maestro.csv.
z-score solo a continuas (BMI, MAP, Hippo_norm, Centiloid). Gender: 1=Male, 2=Female."""
import warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, pyls
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = pd.read_csv("dataset_PLS_principal.csv")
M = pd.read_csv("dataset_PLS_maestro.csv", usecols=["OASISID", "Hypertension", "Diabetes"])
D = D.merge(M, on="OASISID", how="left", validate="1:1")

YV = ["Hippo_norm", "Centiloid"]
CASES = {"Caso1": ["BMI", "MAP", "APOE4_carrier"],
         "Caso2": ["BMI", "MAP", "APOE4_carrier", "Hypertension", "Diabetes"]}
CONT = ["BMI", "MAP", "Hippo_norm", "Centiloid"]
GROUPS, SEXES = ["CN", "MCI"], [("Female", 2), ("Male", 1)]
NB, NP = 1000, 1000

z = lambda a: (a - a.mean(0)) / a.std(0, ddof=1)
cc = lambda A, s: np.array([np.corrcoef(A[:, j], s)[0, 1] for j in range(A.shape[1])])


def prep(sub, cols):
    A = sub[cols].to_numpy(float).copy()
    for j, v in enumerate(cols):
        if v in CONT:
            A[:, j] = (A[:, j] - A[:, j].mean()) / A[:, j].std(ddof=1)
    return A


def boot_indices(X, Y, n_boot, seed=0):
    """Remuestreos seed fija; se descartan los que dejan alguna columna constante (binarias raras)."""
    rng = np.random.RandomState(seed)
    n, out = len(X), []
    while len(out) < n_boot:
        idx = rng.randint(0, n, n)
        if (X[idx].std(0) > 0).all() and (Y[idx].std(0) > 0).all():
            out.append(idx)
    return np.array(out).T


def run(sub, XV):
    X, Y = prep(sub, XV), prep(sub, YV)
    n = len(X)
    bs = boot_indices(X, Y, NB)
    r = pyls.behavioral_pls(X, Y, n_boot=NB, n_perm=NP, seed=0, verbose=False, bootsamples=bs, test_split=0)
    ux, uy = np.asarray(r.x_weights)[:, 0], np.asarray(r.y_weights)
    # loadings = correlacion de cada variable con el score del bloque opuesto
    xl, yl = cc(X, r.y_scores[:, 0]), cc(Y, r.x_scores[:, 0])
    Xz, Yz = z(X), z(Y)
    xb, yb = np.zeros((NB, len(XV))), np.zeros((NB, len(YV)))
    for b in range(NB):
        Xb, Yb = Xz[bs[:, b]], Yz[bs[:, b]]
        u, _, vt = np.linalg.svd(z(Yb).T @ z(Xb) / (n - 1), full_matrices=False)
        a, _, c = np.linalg.svd(u.T @ uy)          # Procrustes hacia la solucion original
        rot = a @ c
        v = vt.T @ rot
        sy, sx = z(Yb) @ (u @ rot)[:, 0], z(Xb) @ v[:, 0]
        xb[b], yb[b] = cc(X[bs[:, b]], sy), cc(Y[bs[:, b]], sx)
    xci, yci = (np.percentile(a_, [2.5, 97.5], axis=0).T for a_ in (xb, yb))
    # signo LV1 arbitrario: Centiloid (Y) positivo
    if yl[YV.index("Centiloid")] < 0:
        xl, yl, xci, yci = -xl, -yl, -xci[:, ::-1], -yci[:, ::-1]
    return dict(n=n, p=float(r.permres.pvals[0]), var=float(np.asarray(r.varexp)[0]),
                r=float(np.corrcoef(r.x_scores[:, 0], r.y_scores[:, 0])[0, 1]), xl=xl, xci=xci, yl=yl, yci=yci)


results, rows = {}, []
for case, XV in CASES.items():
    cols = XV + YV
    for g in GROUPS:
        for sname, code in SEXES:
            sub = D[(D.Grupo_Cognitivo == g) & (D.Gender == code)].dropna(subset=cols)
            R = run(sub, XV)
            results[(case, g, sname)] = R
            for blk, names, ld, ci in (("X", XV, R["xl"], R["xci"]), ("Y", YV, R["yl"], R["yci"])):
                for v, l, c in zip(names, ld, ci):
                    rows.append(dict(Grupo=g, Sexo=sname, Bloque=blk, Variable=v, Loading=l, CI_lower=c[0],
                                     CI_upper=c[1], Significativo=bool(c[0] > 0 or c[1] < 0),
                                     N=R["n"], p_perm=R["p"], Caso=case))
L = pd.DataFrame(rows)

for case, XV in CASES.items():
    names = XV + YV
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.5 if case == "Caso1" else 7.5), sharex=True)
    for i, (sname, _) in enumerate(SEXES):
        for j, g in enumerate(GROUPS):
            ax, R = axes[i, j], results[(case, g, sname)]
            d = L[(L.Caso == case) & (L.Grupo == g) & (L.Sexo == sname)].set_index("Variable").loc[names]
            ax.axvline(0, color="black", lw=0.8)
            for k, v in enumerate(names):
                r_ = d.loc[v]
                ax.barh(k, r_.Loading, color="#d62728" if r_.Significativo else "#9e9e9e", height=0.65)
                ax.errorbar(r_.Loading, k, xerr=[[r_.Loading - r_.CI_lower], [r_.CI_upper - r_.Loading]],
                            color="black", capsize=2.5, lw=1)
            ax.axhline(len(XV) - 0.5, color="grey", lw=0.8, ls=":")
            ax.set_yticks(range(len(names)))
            ax.set_yticklabels([f"{v} (X)" if k < len(XV) else f"{v} (Y)" for k, v in enumerate(names)])
            ax.set_ylim(len(names) - 0.4, -0.6); ax.set_xlim(-1.05, 1.05)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            ax.text(0.98, 1.0, f"N = {R['n']}  p = {R['p']:.3f}", transform=ax.transAxes, fontsize=8,
                    ha="right", va="bottom")
            if i == 0:
                ax.set_title(g, fontsize=12, fontweight="bold", loc="left")
            if j == 0:
                ax.set_ylabel(sname, fontsize=12, fontweight="bold")
            if i == 1:
                ax.set_xlabel("Loading LV1 (IC bootstrap 95%)")
    fig.suptitle(f"PLS LV1: sistemicas (X) vs cerebrales (Y) - {case.replace('Caso', 'Caso ')} "
                 "(rojo = IC no cruza 0; gris = IC cruza 0)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"PLS_{case}_CN_MCI_4panel.svg")
    fig.savefig(f"PLS_{case}_CN_MCI_4panel.png", dpi=200)
    plt.close(fig)
    L[L.Caso == case].drop(columns="Caso").to_excel(f"PLS_{case}.xlsx", index=False, sheet_name="Loadings_LV1")

for case in CASES:
    print("\n==", case)
    for (c, g, s), R in results.items():
        if c != case:
            continue
        d = L[(L.Caso == c) & (L.Grupo == g) & (L.Sexo == s)]
        top = d.reindex(d.Loading.abs().sort_values(ascending=False).index).head(3)
        print(f"{g}_{s}: N={R['n']} p={R['p']:.3f} var={R['var']*100 if R['var']<=1 else R['var']:.1f}% r={R['r']:.2f}\n  signif: {list(d[d.Significativo].Variable)}\n  top3: "
              + ", ".join(f"{v}({l:+.2f})" for v, l in zip(top.Variable, top.Loading)))
