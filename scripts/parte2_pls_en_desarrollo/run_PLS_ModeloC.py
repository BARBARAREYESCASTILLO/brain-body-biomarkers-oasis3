"""Behavioral PLS (pyls.behavioral_pls) - Modelo C, OASIS-3, complete-case."""
import warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, pyls
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = pd.read_csv("dataset_PLS_principal.csv")
XV, YV = ["Age", "Centiloid", "Hippo_norm"], ["CDRTOT", "MMSE"]
D = D.dropna(subset=XV + YV).reset_index(drop=True)
X, Y = D[XV].to_numpy(float), D[YV].to_numpy(float)
n = len(D)

z = lambda a: (a - a.mean(0)) / a.std(0, ddof=1)
# z-score previo: pyls calcula los scores sobre los datos de entrada (sin escalar)
Xr, Yr = X, Y
X, Y = z(Xr), z(Yr)

res = pyls.behavioral_pls(X, Y, n_boot=1000, n_perm=1000, seed=0, verbose=False)
nlv = res.x_scores.shape[1]
varexp = np.asarray(res.varexp)
if varexp.max() <= 1:
    varexp = varexp * 100
pvals = np.asarray(res.permres.pvals)

corr_cols = lambda A, s: np.array([np.corrcoef(A[:, j], s)[0, 1] for j in range(A.shape[1])])

# Clinical loadings: pyls (corr de Y con X-scores) + IC bootstrap de pyls
y_load = np.asarray(res.y_loadings)
y_ci = np.asarray(res.bootres.y_loadings_ci)  # (T, L, 2)

# X loadings: corr de cada X con Y-scores; IC con los mismos bootsamples de pyls (Procrustes)
Xz, Yz = z(X), z(Y)
u0 = np.asarray(res.y_weights)
bs = np.asarray(res.bootres.bootsamples)
xl_boot = np.zeros((bs.shape[1], X.shape[1], nlv))
yl_boot = np.zeros((bs.shape[1], Y.shape[1], nlv))
for b in range(bs.shape[1]):
    idx = bs[:, b]
    Xb, Yb = X[idx], Y[idx]
    ub, sb, _ = np.linalg.svd(z(Yb).T @ z(Xb) / (n - 1), full_matrices=False)
    a, _, c = np.linalg.svd(ub.T @ u0)
    ur = ub @ (a @ c)
    sy = z(Yb) @ ur
    sx = z(Xb) @ ((z(Xb).T @ sy) / np.linalg.norm(z(Xb).T @ sy, axis=0))
    for k in range(nlv):
        xl_boot[b, :, k] = corr_cols(Xb, sy[:, k])
        yl_boot[b, :, k] = corr_cols(Yb, sx[:, k])
x_load = np.stack([corr_cols(X, res.y_scores[:, k]) for k in range(nlv)], 1)
x_ci = np.percentile(xl_boot, [2.5, 97.5], axis=0).transpose(1, 2, 0)  # (B, L, 2)
yl_ci_chk = np.percentile(yl_boot, [2.5, 97.5], axis=0).transpose(1, 2, 0)

sheets = {}
sheets["PLS_variance"] = pd.DataFrame({
    "LV": [f"LV{k+1}" for k in range(nlv)], "Singular_value": res.singvals,
    "Varianza_explicada_pct": varexp, "p_perm": pvals,
    "r_Xscore_Yscore": [np.corrcoef(res.x_scores[:, k], res.y_scores[:, k])[0, 1] for k in range(nlv)],
    "N": n, "n_boot": 1000, "n_perm": 1000, "seed": 0})
for k in range(nlv):
    sheets[f"Clinical_loadings_LV{k+1}"] = pd.DataFrame({
        "Variable": YV, "Loading": y_load[:, k], "CI_low": y_ci[:, k, 0], "CI_high": y_ci[:, k, 1],
        "CI_no_cruza_0": (y_ci[:, k, 0] > 0) | (y_ci[:, k, 1] < 0)})
for k in range(nlv):
    sheets[f"X_loadings_LV{k+1}"] = pd.DataFrame({
        "Variable": XV, "Loading": x_load[:, k], "CI_low": x_ci[:, k, 0], "CI_high": x_ci[:, k, 1],
        "CI_no_cruza_0": (x_ci[:, k, 0] > 0) | (x_ci[:, k, 1] < 0),
        "Weight": res.x_weights[:, k], "BSR": res.bootres.x_weights_normed[:, k]})
sc = D[["OASISID", "Grupo_Cognitivo"]].copy()
for k in range(nlv):
    sc[f"X_score_LV{k+1}"] = res.x_scores[:, k]
    sc[f"Y_score_LV{k+1}"] = res.y_scores[:, k]
sheets["Scores"] = sc
with pd.ExcelWriter("PLS_OASIS_ModeloC.xlsx") as w:
    for name, df in sheets.items():
        df.to_excel(w, sheet_name=name, index=False)

# Figura LV1
fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={"width_ratios": [3, 2]})
for ax, (title, names, ld, ci) in zip(axes, [("X loadings (LV1)", XV, x_load[:, 0], x_ci[:, 0]),
                                             ("Clinical loadings (LV1)", YV, y_load[:, 0], y_ci[:, 0])]):
    sig = (ci[:, 0] > 0) | (ci[:, 1] < 0)
    pos = np.arange(len(names))[::-1]
    ax.barh(pos, ld, color=["#d62728" if s else "#9e9e9e" for s in sig], xerr=[ld - ci[:, 0], ci[:, 1] - ld],
            error_kw={"ecolor": "black", "capsize": 3, "lw": 1})
    ax.set_yticks(pos); ax.set_yticklabels(names)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Loading (IC bootstrap 95%)"); ax.set_title(title)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.suptitle(f"PLS OASIS-3 Modelo C - LV1 ({varexp[0]:.1f}% var, p={pvals[0]:.3f}, N={n})\n"
             "rojo = IC no cruza 0; gris = IC cruza 0", fontsize=10)
fig.tight_layout()
fig.savefig("PLS_OASIS_LV1_loadings.svg")

print(f"N={n}")
for name in ["PLS_variance", "Clinical_loadings_LV1", "X_loadings_LV1"]:
    print(sheets[name].round(4).to_string(index=False))
print("max|diff| IC Y pyls vs propio:", np.abs(yl_ci_chk[:,0] - y_ci[:,0]).max())
