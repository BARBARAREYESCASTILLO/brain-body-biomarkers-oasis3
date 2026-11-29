import os
import glob
import collections
import numpy as np
import ants

DIR_JAC = r"C:\Barbara_Reyes\jacobianos"
archivos = sorted(glob.glob(os.path.join(DIR_JAC, "*.nii.gz")))

filas = []
for a in archivos:
    img = ants.image_read(a)
    d = img.numpy()
    nombre = os.path.basename(a)
    f = dict(
        nombre=nombre,
        shape=tuple(img.shape),
        spacing=tuple(round(x, 4) for x in img.spacing),
        origin=tuple(round(x, 3) for x in img.origin),
        direction=tuple(np.round(img.direction, 4).ravel()),
        orient=img.orientation,
        grupo="Sano" if "Sano_Estable" in nombre else "Conv",
        fov=tuple(round(s * p, 1) for s, p in zip(img.shape, img.spacing)),
        vmin=float(d.min()), vmax=float(d.max()), media=float(d.mean()),
        nonzero=float((d != 0).mean()),
    )
    filas.append(f)
    print(f"\n{nombre}")
    for k in ("shape", "spacing", "origin", "direction", "orient", "fov"):
        print(f"  {k}: {f[k]}")
    print(f"  intensidad: min={f['vmin']:.3f} max={f['vmax']:.3f} media={f['media']:.3f} no-cero={f['nonzero']:.2%}")

print("\n=== RESUMEN POR SHAPE ===")
c = collections.Counter(f["shape"] for f in filas)
print(f"{'shape':<20}| cantidad de sujetos")
for s, n in c.most_common():
    print(f"{str(s):<20}| {n}")
pred = c.most_common(1)[0][0]
print("Geometria predominante (shape):", pred, f"({c[pred]}/{len(filas)})")

print("\n=== GEOMETRIA COMPLETA (shape, spacing, origin, direction) ===")
cg = collections.Counter((f["shape"], f["spacing"], f["origin"], f["direction"]) for f in filas)
print("Geometrias unicas:", len(cg))
for i, (g, n) in enumerate(cg.most_common(), 1):
    print(f"[{i}] n={n} shape={g[0]} spacing={g[1]} origin={g[2]}")
    print(f"     direction={g[3]}")

print("\n=== POR SHAPE: grupo, spacing, orientacion, FOV (mm) ===")
for s in c:
    sub = [f for f in filas if f["shape"] == s]
    print(f"{s}: n={len(sub)}",
          "| grupos:", dict(collections.Counter(f["grupo"] for f in sub)),
          "| spacing:", set(f["spacing"] for f in sub),
          "| orient:", set(f["orient"] for f in sub),
          "| FOV:", set(f["fov"] for f in sub))
    print("   sujetos:", [f["nombre"].split("_")[0] for f in sub])

print("\n=== VEREDICTO ===")
print("Shapes distintos:", len(c), "| spacings distintos:", len(set(f["spacing"] for f in filas)),
      "| origenes distintos:", len(set(f["origin"] for f in filas)),
      "| directions distintas:", len(set(f["direction"] for f in filas)))
