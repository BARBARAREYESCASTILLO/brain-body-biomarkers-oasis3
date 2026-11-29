"""PLS LV1 (pyls.behavioral_pls) por grupo (CN, MCI) x sexo. Y = CDRTOT/MMSE (CDRTOT constante -> solo MMSE),
igual que run_PLS_grupos_sexo.py. Y no se muestra en las figuras. Gender: 1=Male, 2=Female.
Caso 1: X = Age, BMI, MAP, APOE4_carrier, Centiloid, Hippo_norm
Caso 2: Caso 1 + Hypertension, Diabetes
Ambos casos usan la misma muestra (complete-case del Caso 2) para que solo difieran las variables."""
import warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, pyls
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = pd.read_csv("dataset_PLS_principal.csv")
M = pd.read_csv("dataset_PLS_maestro.csv", usecols=["OASISID", "Hypertension", "Diabetes"])
D = D.merge(M, on="OASISID", how="left", validate="1:1")

CASES = {
    "Caso1": ["Age", "BMI", "MAP", "APOE4_carrier", "Centiloid", "Hippo_norm"],
    "Caso2": ["Age", "BMI", "MAP", "APOE4_carrier", "Centiloid", "Hippo_norm", "Hypertension", "Diabetes"],
}
CONT = ["Age", "BMI", "MAP", "Centiloid", "Hippo_norm"]
YV = ["CDRTOT", "MMSE"]
GROUPS, SEXES = ["CN", "MCI"], [("Female", 2), ("Male", 1)]
NB, NP = 1000, 1000

z = lambda a: (a - a.mean(0)) / a.std(0, ddof=1)
cc = lambda A, s: np.array([np.corrcoef(A[:, j], s)[0, 1] for j in range(A.shape[1])])


def prep(sub, XV, yv):
    """z-score solo en continuas; binarias sin escalar."""
    X = sub[XV].to_numpy(float).copy()
    for j, v in enumerate(XV):
        if v in CONT:
            X[:, j] = (X[:, j] - X[:, j].mean()) / X[:, j].std(ddof=1)
    return X, z(sub[yv].to_numpy(float))


def boot_indices(X, Y, n_boot, seed=0):
    """Remuestreos con reemplazo (seed fija); se descartan los que dejan alguna columna constante."""
    rng = np.random.RandomState(seed)
    n, out = len(X), []
    while len(out) < n_boot:
        idx = rng.randint(0, n, n)
        if (X[idx].std(0) > 0).all() and (Y[idx].std(0) > 0).all():
            out.append(idx)
    return np.array(out).T


def run(sub, XV, yv):
    X, Y = prep(sub, XV, yv)
    n = len(X)
    bsamp = boot_indices(X, Y, NB)
    r = pyls.behavioral_pls(X, Y, n_boot=NB, n_perm=NP, seed=0, verbose=False, bootsamples=bsamp)
    u0 = np.asarray(r.y_weights)
    bs = bsamp
    Xs = z(X)  # pyls estandariza internamente; los loadings son correlaciones (invariantes a la escala)
    xl = cc(X, r.y_scores[:, 0])
    xb = np.zeros((bs.shape[1], len(XV)))
    for b in range(bs.shape[1]):
        Xb, Yb = Xs[bs[:, b]], Y[bs[:, b]]
        ub, _, _ = np.linalg.svd(z(Yb).T @ z(Xb) / (n - 1), full_matrices=False)
        a, _, c = np.linalg.svd(ub.T @ u0)
        sy = z(Yb) @ (ub @ (a @ c))
        xb[b] = cc(X[bs[:, b]], sy[:, 0])
    xci = np.percentile(xb, [2.5, 97.5], axis=0).T
    if xl[XV.index("Centiloid")] < 0:
        xl, xci = -xl, -xci[:, ::-1]
    return dict(n=n, p=float(r.permres.pvals[0]), xl=xl, xci=xci)


ALLX = CASES["Caso2"]
base = D.dropna(subset=ALLX + YV)
print(f"N complete-case comun (Caso 2 + Y): {len(base)} de {len(D)}")

results, rows = {}, []
for case, XV in CASES.items():
    for g in GROUPS:
        for sname, code in SEXES:
            sub = base[(base.Grupo_Cognitivo == g) & (base.Gender == code)]
            yv = [v for v in YV if sub[v].std(ddof=1) > 0]
            R = run(sub, XV, yv)
            results[(case, g, sname)] = R
            for v, l, ci in zip(XV, R["xl"], R["xci"]):
                rows.append(dict(Caso=case, Grupo=g, Sexo=sname, Variable=v, Loading=l, CI_lower=ci[0],
                                 CI_upper=ci[1], Significativo=bool(ci[0] > 0 or ci[1] < 0), N=R["n"], p_perm=R["p"]))
L = pd.DataFrame(rows)

for case, XV in CASES.items():
    fig, axes = plt.subplots(2, 2, figsize=(9, 7), sharex=True)
    for i, (sname, _) in enumerate(SEXES):
        for j, g in enumerate(GROUPS):
            ax, R = axes[i, j], results[(case, g, sname)]
            d = L[(L.Caso == case) & (L.Grupo == g) & (L.Sexo == sname)].set_index("Variable").loc[XV]
            ax.axvline(0, color="black", lw=0.8)
            for k, v in enumerate(XV):
                r_ = d.loc[v]
                ax.barh(k, r_.Loading, color="#d62728" if r_.Significativo else "#9e9e9e", height=0.65)
                ax.errorbar(r_.Loading, k, xerr=[[r_.Loading - r_.CI_lower], [r_.CI_upper - r_.Loading]],
                            color="black", capsize=2.5, lw=1)
            ax.set_yticks(range(len(XV))); ax.set_yticklabels(XV)
            ax.set_ylim(len(XV) - 0.4, -0.6); ax.set_xlim(-1.05, 1.05)
            for sp in ("top", "right"):
                ax.spines[sp].set_visible(False)
            ax.text(0.98, 1.0, f"N = {R['n']}  p = {R['p']:.3f}", transform=ax.transAxes, fontsize=8,
                                ha="right", va="bottom")
            if i == 0:
                ax.set_title(g, fontsize=12, fontweight="bold")
            if j == 0:
                ax.set_ylabel(sname, fontsize=12, fontweight="bold")
            if i == 1:
                ax.set_xlabel("Loading LV1 (IC bootstrap 95%)")
    fig.suptitle(f"PLS LV1 loadings por grupo cognitivo y sexo - {case.replace('Caso', 'Caso ')} "
                 "(rojo = IC no cruza 0; gris = IC cruza 0)", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"PLS_Loadings_CN_MCI_Sex_{case}.svg")
    fig.savefig(f"PLS_Loadings_CN_MCI_Sex_{case}.png", dpi=200)
    plt.close(fig)

with pd.ExcelWriter("PLS_Loadings_CN_MCI_Sex_Casos.xlsx") as w:
    for case in CASES:
        L[L.Caso == case].drop(columns="Caso").to_excel(w, sheet_name=f"Loadings_LV1_{case}", index=False)

pd.set_option("display.width", 200)
for case in CASES:
    print("\n==", case)
    for (c, g, s), R in results.items():
        if c != case:
            continue
        d = L[(L.Caso == c) & (L.Grupo == g) & (L.Sexo == s)]
        print(f"{g}_{s}: N={R['n']} p={R['p']:.3f} | signif: {list(d[d.Significativo].Variable)}")
