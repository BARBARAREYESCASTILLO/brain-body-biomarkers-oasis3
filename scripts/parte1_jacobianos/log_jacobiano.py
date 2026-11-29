import os
import glob
import numpy as np
import pandas as pd
import ants
import matplotlib.pyplot as plt
import seaborn as sns


# ==============================================================================
# 1. CONFIGURACIÓN DE RUTAS Y DATOS
# ==============================================================================
dir_jacobianos = r"C:\Barbara_Reyes\jacobianos"


# Búsqueda flexible de archivos de mapas Jacobianos
patrones = [
    os.path.join(dir_jacobianos, "*_Jacobiano.nii.gz"),
    os.path.join(dir_jacobianos, "*_jacobiano.nii.gz"),
    os.path.join(dir_jacobianos, "*.nii.gz")
]

archivos_jac = []
for p in patrones:
    encontrados = glob.glob(p)
    if encontrados:
        archivos_jac = sorted(list(set(encontrados)))
        break

print(f"--- INICIANDO EXTRACCIÓN MULTIMÉTRICA SOBRE {len(archivos_jac)} SUJETOS ---")

# VERIFICACIÓN DE SEGURIDAD
if len(archivos_jac) == 0:
    print(f"\n[ERROR] No se encontraron archivos .nii.gz en: '{dir_jacobianos}'")
    print("Por favor, verifica:")
    print("1. Que la carpeta 'resultados_jacobiano' exista en esa ruta.")
    print("2. Los nombres exactos de los archivos guardados en esa carpeta.")
    exit()


registros_multimetricos = []

for archivo in archivos_jac:
    nombre_file = os.path.basename(archivo)
    partes = nombre_file.replace('_Jacobiano.nii.gz', '').replace('_jacobiano.nii.gz', '').split('_')
    
    sujeto_id = partes[0]
    grupo = "_".join(partes[1:]) if len(partes) > 1 else "Desconocido"

    # a) Cargar volumen Jacobiano J
    jac_img = ants.image_read(archivo)
    jac_data = jac_img.numpy()
    
    # Máscara de tejido cerebral (filtrar fondo)
    mascara = jac_data > 0.1
    voxeles_j = jac_data[mascara]

    if len(voxeles_j) == 0:
        continue

    # b) Métricas de Determinante Jacobiano (J)
    j_mediana = float(np.median(voxeles_j))
    pct_atrofia_j = float(np.mean(voxeles_j <= 0.85) * 100)

    # c) Métrica de Log-Jacobiano (log J): Simetrización matemática
    log_j_data = np.log(np.clip(voxeles_j, 1e-5, None))
    log_j_mediana = float(np.median(log_j_data))
    pct_atrofia_log_j = float(np.mean(log_j_data <= np.log(0.85)) * 100)

    # Nota del repositorio: la version original generaba aqui espesor entorrinal, MMSE, edad,
    # educacion y sexo SIMULADOS (np.random). Se elimino: no se usaba en las metricas ni en la figura.
    # J_hipocampo_mediano es la mediana de J en todo el volumen con J > 0.1 (sin mascara de hipocampo).
    registros_multimetricos.append({
        'subject': sujeto_id,
        'Grupo': grupo,
        'J_hipocampo_mediano': round(j_mediana, 4),
        'Pct_Atrofia_J085': round(pct_atrofia_j, 2),
        'Log_J_mediano': round(log_j_mediana, 4),
        'Pct_Atrofia_LogJ': round(pct_atrofia_log_j, 2),
    })

# Convertir a DataFrame y mapear sexo numérico
df_plot = pd.DataFrame(registros_multimetricos)
from scipy.stats import mannwhitneyu

print("\n" + "="*70)
print("COMPARACIÓN ENTRE GRUPOS")
print("="*70)

grupo_sano = df_plot[df_plot["Grupo"] == "Sano_Estable"]
grupo_conv = df_plot[df_plot["Grupo"] == "Progresion_CDR3"]

print(f"Sanos: {len(grupo_sano)}")
print(f"Conversores: {len(grupo_conv)}")

metricas = [
    "J_hipocampo_mediano",
    "Log_J_mediano",
    "Pct_Atrofia_J085"
]

resultados = []

p_values = {}

for metrica in metricas:

    stat, p = mannwhitneyu(
        grupo_sano[metrica],
        grupo_conv[metrica],
        alternative="two-sided"
    )

    p_values[metrica] = p



    resultados.append({
        "Metrica": metrica,
        "Media_Sanos": grupo_sano[metrica].mean(),
        "Media_Conversores": grupo_conv[metrica].mean(),
        "p": p
    })

df_resumen = pd.DataFrame(resultados)

print("\n")
print(df_resumen.round(4))

sns.set_theme(style="whitegrid")

fig, axes = plt.subplots(1,3, figsize=(18,5))

for ax, metrica in zip(axes, metricas):

    sns.boxplot(
        data=df_plot,
        x="Grupo",
        y=metrica,
        width=0.45,
        showfliers=False,
        palette=["#4C72B0","#DD8452"],
        ax=ax
    )

    sns.swarmplot(
        data=df_plot,
        x="Grupo",
        y=metrica,
        color="black",
        size=6,
        ax=ax
    )

    ax.set_title(
        f"{metrica}\np = {p_values[metrica]:.4f}"
    )

os.makedirs("figuras_reporte", exist_ok=True)

ruta_fig = os.path.join(
    "figuras_reporte",
    "violinplot_jacobianos.png"
)

plt.savefig(
    ruta_fig,
    dpi=300,
    bbox_inches="tight"
)

print(f"\nFigura guardada en: {ruta_fig}")
plt.tight_layout()
plt.show()