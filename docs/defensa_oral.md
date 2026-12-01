# Guía para la defensa oral

Explicaciones simples, para decirlas en voz alta. Cada sección tiene una frase corta, una explicación y las preguntas probables del comité.

> **Convención de colores (todas las figuras de Jacobianos):** 🔴 **rojo = contracción** (J < 1, log J < 0, atrofia) · 🔵 **azul = expansión** (J > 1, log J > 0, por ejemplo ventrículos) · blanco o gris = sin cambio.
> En las figuras **PLS** el rojo significa otra cosa: loading estable (IC 95 % no cruza 0). Gris = no estable.

---

## ¿Qué hace ANTs?

**En una frase:** ANTs (*Advanced Normalization Tools*) es una caja de herramientas para alinear imágenes médicas y medir cómo cambian.

**Explicación:** dos resonancias de la misma persona tomadas con años de diferencia nunca quedan en la misma posición: la cabeza se mueve, cambia el ángulo y, además, el cerebro cambió. ANTs encuentra la transformación que lleva una imagen sobre la otra. Usé **ANTsPy**, su versión para Python, con tres funciones: corregir intensidades (N4), registrar (SyN) y calcular el Jacobiano.

**Pregunta probable:** *¿Por qué ANTs y no otra herramienta?* → SyN es de los algoritmos de registro deformable con mejor desempeño en comparaciones independientes (Klein et al., 2009) y calcula el Jacobiano directamente.

---

## ¿Qué hace SyN?

**En una frase:** SyN deforma la imagen de seguimiento hasta que calza con la basal, vóxel a vóxel, sin romper ni plegar el tejido.

**Explicación:**
1. Primero hace una alineación **afín**: mueve, rota, escala y estira la imagen completa.
2. Después hace la parte **deformable**: estira y encoge localmente, región por región.
3. Es **simétrico**: deforma las dos imágenes hacia un punto medio, así el resultado no depende de cuál se eligió como referencia.
4. Es **difeomórfico**: la deformación es suave e invertible, así que el tejido no se rompe ni se pliega sobre sí mismo.

En mi caso: **basal = fija** (la referencia), **seguimiento = móvil**.

**Preguntas probables:**
- *¿Qué parámetros usaste?* → Los de ANTsPy por defecto para `'SyN'` (afín + deformable, información mutua). ⚠️ El script por lotes está pendiente de recuperar (TODO).
- *¿El Jacobiano incluye la parte afín?* → No. Uso solo el campo deformable (`fwdtransforms[0]`), así que mide cambios **locales** después de corregir la escala global.

---

## ¿Qué es el campo de deformación?

**En una frase:** es un mapa de flechas: para cada vóxel de la imagen basal dice hacia dónde moverse para encontrar el punto equivalente en el seguimiento.

**Explicación:** se puede pensar como una malla elástica sobre el cerebro. Donde el tejido se achicó entre las dos sesiones, la malla se comprime; donde se agrandó (por ejemplo, los ventrículos), se estira. El campo guarda un vector 3D (desplazamiento en x, y, z) por vóxel.

**Pregunta probable:** *¿Cómo sabes que el registro funcionó?* → Revisé las inversiones topológicas (J ≤ 0) y los rangos de J en `calibracion.py`, e inspeccioné visualmente la superposición en las figuras.

---

## ¿Qué representa el Jacobiano?

**En una frase:** el Jacobiano dice cuánto cambió el volumen en cada punto: si un cubito de tejido creció o se achicó.

**Explicación:** se calcula a partir del campo de deformación (es el determinante de su matriz de derivadas).
- **J = 1**: el volumen no cambió.
- **J = 0.85**: ese punto perdió el 15 % de su volumen → **atrofia** (🔴 rojo en las figuras).
- **J = 1.2**: creció un 20 % → **expansión** (🔵 azul; típico de los ventrículos, que ocupan el espacio que deja el tejido perdido).

Con eso definí tres biomarcadores: la mediana de J, la mediana de log J y el **porcentaje de vóxeles con J ≤ 0.85** (atrofia de al menos 15 %).

**Preguntas probables:**
- *¿Por qué el umbral 0.85?* → Marca una pérdida de volumen de al menos 15 %, separada del rango estable (0.95–1.05). TODO: agregar una justificación bibliográfica o un análisis de sensibilidad con otros umbrales.
- *¿J_hipocampo_mediano es del hipocampo?* → ⚠️ **Hoy no**: se calcula en todo el volumen. Respuesta honesta: "el nombre refleja el objetivo; en la versión actual es global, y aplicar la máscara hipocampal de FreeSurfer es el siguiente paso".
- *¿Por qué no comparaste vóxel a vóxel entre grupos?* → Cada Jacobiano está en el espacio nativo de su sujeto. Para compararlos habría que llevarlos a un espacio común (MNI). Por eso los resumí en biomarcadores individuales.

---

## ¿Por qué se usa el Log-Jacobiano?

**En una frase:** porque trata igual la expansión y la contracción.

**Explicación:** en J, duplicar el volumen da J = 2 (+1 sobre 1), pero perder la mitad da J = 0.5 (solo −0.5). La escala está desbalanceada. Con el logaritmo: log 2 = **+0.69** y log 0.5 = **−0.69**, la misma distancia a cero. Ventajas:
- cero significa "sin cambio", positivo es expansión y negativo es contracción;
- la distribución queda más simétrica, mejor para promediar y comparar;
- en las figuras, un mapa de color divergente centrado en 0 se lee directo: **rojo = contracción (atrofia), azul = expansión**.

**Pregunta probable:** *¿Por qué los ventrículos salen azules?* → Porque se agrandan (expansión): ocupan el espacio que deja el tejido perdido. El rojo marca dónde se perdió tejido.

---

## ¿Qué es Hippo_norm?

**En una frase:** el volumen del hipocampo dividido por el volumen intracraneal.

**Explicación:** el hipocampo es una de las primeras estructuras que se atrofia en Alzheimer. Pero una persona con cabeza grande tiene un hipocampo grande sin que eso signifique estar más sana. Al dividir por el volumen intracraneal (que no cambia con la edad adulta), el valor queda **corregido por tamaño de cabeza**. Ambos volúmenes vienen de FreeSurfer en OASIS-3.

**Pregunta probable:** *¿Por qué dividir y no ajustar por regresión?* → Es la normalización más simple y fácil de interpretar. El ajuste por regresión es una alternativa válida (TODO: considerarla en la versión final).

---

## ¿Qué significa un loading positivo o negativo en PLS?

**En una frase:** el loading dice si una variable sube o baja junto con el patrón que encontró el PLS, y con qué fuerza.

**Explicación:** PLS busca una "receta" que combine las variables del cuerpo (X) y otra para las del cerebro (Y), tales que ambas recetas varíen juntas entre personas. El loading es la **correlación** de cada variable con esa receta (va de −1 a +1).
- **Mismo signo** (ambas positivas o ambas negativas): las variables **suben juntas**.
- **Signo opuesto**: cuando una sube, la otra baja.
- **Tamaño**: cuanto más lejos de 0, más pesa en el patrón.
- El **signo global es arbitrario**: invertir todos los signos da el mismo resultado. Yo lo fijé para que Centiloid sea positivo.

Ejemplo de lectura (ilustrativo, no es un resultado): si Centiloid es +0.6, Hippo_norm es −0.5 y APOE4 es +0.4, se lee "más amiloide va con hipocampo más chico y con ser portador de APOE4".

---

## ¿Cómo interpretar bootstrap y permutation testing?

Son dos preguntas distintas.

### Permutación → ¿el patrón es real o puede ser azar?
Se desordena al azar qué persona tiene qué valores de cerebro (la relación cuerpo–cerebro se rompe) y se repite el PLS 1000 veces. Si el patrón real es más fuerte que casi todos los desordenados, no es azar.
- **p < 0.05**: la variable latente es significativa.
- Con 1000 permutaciones, el p mínimo es ≈ 0.001.

### Bootstrap → ¿qué variables son confiables dentro del patrón?
Se arman 1000 muestras nuevas sacando personas al azar, con repetición, y se recalcula el PLS cada vez. Así se ve cuánto "baila" cada loading.
- **Intervalo de confianza 95 % que no cruza 0** → loading **estable** (rojo en las figuras PLS; aquí el rojo **no** significa contracción).
- **Cruza 0** → no se puede decir si aporta (gris).
- Cada remuestreo se alinea con el original (Procrustes), porque la LV puede salir rotada o con el signo invertido.

**Resumen para decir:** "La permutación me dice **si** hay un patrón; el bootstrap me dice **qué variables** lo sostienen de forma confiable."

**Pregunta probable:** *¿Un p significativo con loadings grises?* → El patrón global existe, pero ninguna variable por separado es lo bastante estable; suele pasar con N chico.

---

## Sobre el estado del trabajo (para dejarlo claro desde el inicio)

- **Parte I (completada):** pipeline de Jacobianos con 29 sujetos (17 sanos estables, 12 conversores), biomarcadores y figuras longitudinales.
- **Parte II:** PLS cerebro–cuerpo adaptado del código de Farahani, un modelo por grupo (sanos y conversores), con los scores evaluados por sexo. Cada grupo muestra un patrón distinto: en los conversores el cambio cerebral covaría con la presión arterial media; en los sanos, con la edad y el tiempo de seguimiento. Sin LV significativas por grupo (p ≥ 0.11). Por sexo (como Farahani), en las **mujeres** la LV1 es significativa (p = 0.048): más presión arterial e hipertensión ↔ más contracción cerebral. En los hombres no es confiable (depende de un solo sujeto con diabetes).
- **Pregunta probable:** *¿p = 0.048 es un hallazgo?* → Es exploratorio: está justo bajo 0.05 y se probaron varios modelos sin corrección. Es una hipótesis para confirmar con más sujetos, coherente con que la presión arterial también apareció en los conversores.
- **Mensaje:** mirar solo el cerebro no basta; hay que evaluar el cuerpo junto con el cerebro.

Frase sugerida: *"La primera parte construyó biomarcadores estructurales individuales a partir del registro longitudinal; la segunda, en curso, busca integrarlos con factores sistémicos para entender la relación cuerpo–cerebro en el envejecimiento."*
