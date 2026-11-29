import nibabel as nib
import pandas as pd
import numpy as np
import os
import glob

def inspeccionar_y_calibrar_jacobianos(
    directorio_jacobianos=r"C:\Barbara_Reyes\jacobianos",
    salida_qc_csv="qc_jacobianos_20v20.csv"
):
    """
    Realiza la inspección de calidad numérica y calcula el porcentaje de vóxeles 
    con atrofia y expansión para la cohorte procesada.
    """
    patron = os.path.join(directorio_jacobianos, "*_Jacobiano.nii.gz")
    archivos_jac = sorted(glob.glob(patron))

    if len(archivos_jac) == 0:
        print(f"No se encontraron archivos Jacobianos en '{directorio_jacobianos}'.")
        print("Asegúrate de haber ejecutado el script del Día 2 primero.")
        return

    print(f"Iniciando control de calidad sobre {len(archivos_jac)} volúmenes Jacobianos...")

    reporte_qc = []

    for archivo in archivos_jac:
        nombre_base = os.path.basename(archivo)
        partes = nombre_base.replace('_Jacobiano.nii.gz', '').split('_')
        
        sujeto_id = partes[0]
        grupo = "_".join(partes[1:]) if len(partes) > 1 else "Desconocido"

        # 1. Cargar volumen NIfTI del Jacobiano
        jac_img = nib.load(archivo)
        jac_data = jac_img.get_fdata(dtype=np.float32)

        # 2. Filtrar el fondo (vóxeles fuera del cerebro con valor 0 o muy cercano a 0)
        mascara_cerebro = jac_data > 0.1
        voxeles_cerebro = jac_data[mascara_cerebro]

        if len(voxeles_cerebro) == 0:
            print(f"Advertencia: El volumen {nombre_base} parece estar vacío.")
            continue

        # 3. Métricas de Estabilidad Matemática
        j_min = float(np.min(voxeles_cerebro))
        j_max = float(np.max(voxeles_cerebro))
        j_media = float(np.mean(voxeles_cerebro))
        j_mediana = float(np.median(voxeles_cerebro))
        
        # Inversiones topológicas (J <= 0 indicaría plegamiento erróneo de la malla 3D)
        inversiones = int(np.sum(voxeles_cerebro <= 0))

        # 4. Conteo de Vóxeles según Umbrales Anatómicos Calibrados
        total_vox = len(voxeles_cerebro)
        
        vox_atrofia_severa = np.sum(voxeles_cerebro <= 0.85)  # Perdió >= 15% de volumen
        vox_atrofia_moderada = np.sum((voxeles_cerebro > 0.85) & (voxeles_cerebro <= 0.95))
        vox_estables = np.sum((voxeles_cerebro > 0.95) & (voxeles_cerebro < 1.05))
        vox_expansion = np.sum(voxeles_cerebro >= 1.15)       # Creció >= 15% (Ventrículos)

        pct_atrofia_severa = round((vox_atrofia_severa / total_vox) * 100, 2)
        pct_expansion = round((vox_expansion / total_vox) * 100, 2)
        pct_estables = round((vox_estables / total_vox) * 100, 2)

        reporte_qc.append({
            'OASISID': sujeto_id,
            'Grupo': grupo,
            'J_Min': round(j_min, 3),
            'J_Max': round(j_max, 3),
            'J_Media': round(j_media, 3),
            'J_Mediana': round(j_mediana, 3),
            'Inversiones_Topologicas': inversiones,
            'Pct_Atrofia_Severa_J0.85': pct_atrofia_severa,
            'Pct_Expansion_J1.15': pct_expansion,
            'Pct_Tejido_Estable': pct_estables,
            'Estado_QC': 'APROBADO' if inversiones == 0 and j_min > 0 else 'REVISAR'
        })

    # 5. Exportar resultados
    df_qc = pd.DataFrame(reporte_qc)
    df_qc.to_csv(salida_qc_csv, index=False)

    print("\n" + "="*70)
    print("¡Control de Calidad (QC) Completado!")
    print("="*70)
    print(df_qc[['OASISID', 'Grupo', 'J_Media', 'Pct_Atrofia_Severa_J0.85', 'Pct_Expansion_J1.15', 'Estado_QC']].to_string(index=False))
    
    # Mostrar resumen comparativo por Grupo
    print("\n--- PROMEDIOS POR GRUPO ---")
    resumen_grupal = df_qc.groupby('Grupo')[['Pct_Atrofia_Severa_J0.85', 'Pct_Expansion_J1.15', 'Pct_Tejido_Estable']].mean()
    print(resumen_grupal.to_string())

    return df_qc

# --- EJECUTAR EN TU CUADERNO ---
df_qc_resultados = inspeccionar_y_calibrar_jacobianos(
    directorio_jacobianos=r"C:\Barbara_Reyes\jacobianos",
    salida_qc_csv="qc_jacobianos_20v20.csv"
)