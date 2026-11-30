# PLS con todos los sujetos juntos (análisis anterior)

PLS cerebro–cuerpo con los 29 sujetos de la cohorte en un solo modelo (sin separar sanos y conversores).

- X (cerebro): `J_hipocampo_mediano`, `Log_J_mediano`, `Pct_Atrofia_J085`
- Y (cuerpo): edad, BMI, MAP, APOE4_carrier, hipertensión, diabetes
- Implementación propia en NumPy (1000 permutaciones, 1000 bootstraps, validación cruzada 80/20)
- Resultado: ninguna LV significativa (LV1: 83 % de covarianza, p = 0.255; MAP es la única carga estable)

Se conserva como referencia. El análisis vigente de la Parte II es el PLS por grupo adaptado de Farahani
(`../pls_por_grupo/`, script `scripts/parte2_pls_en_desarrollo/pls_farahani_por_grupo.py`).

Script: `scripts/parte2_pls_en_desarrollo/pls_todos_los_sujetos/pls_cohorte_jacobianos.py`.
