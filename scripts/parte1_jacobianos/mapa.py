import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt
import os
import glob

def generar_comparacion_visual_20v20(
    directorio_jacobianos=r"C:\Barbara_Reyes\jacobianos",
    directorio_figuras=r"C:\Barbara_Reyes\Magíster_proce\figuras_reporte"
):
    """
    Selecciona un caso representativo Sano y uno Progresor a CDR=3, 
    y genera una figura comparativa triplanar con mapa de calor superpuesto.
    """
    if not os.path.exists(directorio_figuras):
        os.makedirs(directorio_figuras)

    # 1. Buscar archivos Jacobianos guardados
    patron = os.path.join(directorio_jacobianos, "*_Jacobiano.nii.gz")
    archivos = sorted(glob.glob(patron))

    if len(archivos) < 2:
        print("Se necesitan al menos 2 archivos Jacobianos para generar la comparación.")
        print("Asegúrate de que el script del Día 2 haya procesado sujetos de ambos grupos.")
        return

    # Buscar un representante de cada grupo
    archivo_sano = next((f for f in archivos if "Sano" in f), archivos[0])
    archivo_peor = next((f for f in archivos if "Progresion" in f or "CDR3" in f), archivos[-1])

    print(f"Graficando Sano: {os.path.basename(archivo_sano)}")
    print(f"Graficando Progresor: {os.path.basename(archivo_peor)}")

    # 2. Cargar volúmenes con nibabel
    img_jac_sano = nib.load(archivo_sano)
    img_jac_peor = nib.load(archivo_peor)

    arr_sano = img_jac_sano.get_fdata(dtype=np.float32)
    arr_peor = img_jac_peor.get_fdata(dtype=np.float32)

    # 3. Configurar figura (2 Filas x 3 Columnas)
    fig, axes = plt.subplots(2, 3, figsize=(16, 10), facecolor='black')
    plt.suptitle("Comparación de Atrofia Cerebral Focal (Campo Jacobiano 3D)\nOASIS-3: Controles Estables vs. Progresión Severa", 
                 color='white', fontsize=16, fontweight='bold', y=0.98)

    def graficar_corte(ax, array_3d, plano, porcentaje_corte, titulo):
        dim_x, dim_y, dim_z = array_3d.shape
        
        if plano == 'axial':
            idx = int(dim_z * porcentaje_corte)
            corte_anat = np.rot90(array_3d[:, :, idx])
        elif plano == 'coronal':
            idx = int(dim_y * porcentaje_corte)
            corte_anat = np.rot90(array_3d[:, idx, :])
        elif plano == 'sagital':
            idx = int(dim_x * porcentaje_corte)
            corte_anat = np.rot90(array_3d[idx, :, :])

        # Enmascarar región normal (0.95 <= J <= 1.05) para hacerla transparente
        jac_mascarado = np.ma.masked_inside(corte_anat, 0.95, 1.05)

        # Fondo anatómico en escala de grises (usando el mismo Jacobiano o T1w)
        ax.imshow(corte_anat, cmap='gray', vmin=0.5, vmax=1.5)
        
        # Convención del proyecto: rojo = contracción (J < 1), azul = expansión (J > 1)
        im = ax.imshow(jac_mascarado, cmap='coolwarm_r', alpha=0.75, vmin=0.70, vmax=1.30)
        
        ax.set_title(titulo, color='cyan', fontsize=12, pad=8)
        ax.axis('off')
        return im

    # Fila 1: Sujeto Sano
    graficar_corte(axes[0, 0], arr_sano, 'axial', 0.50, "Sano: Axial (Z-Center)")
    graficar_corte(axes[0, 1], arr_sano, 'coronal', 0.55, "Sano: Coronal (Hipocampo)")
    graficar_corte(axes[0, 2], arr_sano, 'sagital', 0.50, "Sano: Sagital")

    # Fila 2: Sujeto Progresor a CDR=3
    graficar_corte(axes[1, 0], arr_peor, 'axial', 0.50, "CDR=3: Axial (Expansión Ventricular)")
    im_ref = graficar_corte(axes[1, 1], arr_peor, 'coronal', 0.55, "CDR=3: Coronal (Atrofia Hipocampal)")
    graficar_corte(axes[1, 2], arr_peor, 'sagital', 0.50, "CDR=3: Sagital")

    # Barra de color común
    cbar_ax = fig.add_axes([0.92, 0.15, 0.02, 0.70])
    cbar = fig.colorbar(im_ref, cax=cbar_ax)
    cbar.set_label('Determinante Jacobiano (J)\n< 0.85: Contracción (Rojo) | > 1.15: Expansión (Azul)', 
                   color='white', fontsize=11, labelpad=15)
    cbar.ax.yaxis.set_tick_params(color='white')
    plt.setp(plt.getp(cbar.ax, 'yticklabels'), color='white')

    # Guardar en alta resolución
    ruta_png = os.path.join(directorio_figuras, "figura_comparativa_jacobiano_20v20.png")
    plt.savefig(ruta_png, dpi=300, bbox_inches='tight', facecolor='black')
    plt.show()

    print(f"\n¡Figura comparativa guardada exitosamente en alta resolución!")
    print(f"Ruta: {ruta_png}")

# --- EJECUTAR EN TU CUADERNO ---
generar_comparacion_visual_20v20()