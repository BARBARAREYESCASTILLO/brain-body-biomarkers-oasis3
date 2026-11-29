# Fundamentos matemáticos

Ecuaciones de los métodos usados en el proyecto. Cuando la implementación del proyecto fija un valor concreto, se indica con **[código]**.

---

## 1. Corrección de inhomogeneidad N4 (Tustison et al., 2010)

> Estado en el proyecto: declarada en la primera entrega; **sin código verificable** (TODO).

Modelo de formación de la imagen:

$$v(\mathbf{x}) = u(\mathbf{x})\,f(\mathbf{x}) + n(\mathbf{x})$$

- $v$: imagen observada · $u$: imagen verdadera · $f$: campo de sesgo (suave, multiplicativo) · $n$: ruido.

Si se ignora el ruido y se toma logaritmo, el sesgo pasa a ser aditivo:

$$\hat v = \log v = \log u + \log f = \hat u + \hat f$$

N4 estima $\hat f$ en forma iterativa:

$$\hat u^{(k)} = \hat v - \hat f^{(k)}, \qquad \hat f^{(k+1)} = \hat f^{(k)} + S\!\left\{\hat u^{(k)} - \mathbb{E}\!\left[\hat u \mid \hat u^{(k)}\right]\right\}$$

- $\mathbb{E}[\hat u \mid \hat u^{(k)}]$ se obtiene "afilando" (*sharpening*) el histograma de intensidades.
- $S\{\cdot\}$ es un ajuste suave con B-splines en varias resoluciones.

Imagen corregida: $u = v / \exp(\hat f)$.

---

## 2. Registro difeomórfico SyN (Avants et al., 2008)

Se busca una transformación $\phi$ que alinee la imagen móvil $J$ (seguimiento) con la fija $I$ (basal). **[código]** `fixed = basal`, `moving = seguimiento`, `type_of_transform='SyN'` (afín + SyN).

**Difeomorfismo.** $\phi$ es suave, invertible y con inversa suave. Se genera integrando un campo de velocidades $\mathbf{v}(\mathbf{x}, t)$:

$$\frac{d\phi(\mathbf{x}, t)}{dt} = \mathbf{v}\big(\phi(\mathbf{x}, t), t\big), \qquad \phi(\mathbf{x}, 0) = \mathbf{x}$$

**Simetría.** SyN deforma *las dos* imágenes hacia un punto medio, con $\phi_1$ (desde $I$) y $\phi_2$ (desde $J$):

$$E(\phi_1, \phi_2) = \int_0^{1/2} \left(\|L\mathbf{v}_1\|^2 + \|L\mathbf{v}_2\|^2\right) dt \;+\; \int_\Omega \Pi\!\left(I \circ \phi_1(\tfrac12),\; J \circ \phi_2(\tfrac12)\right) d\Omega$$

- Primer término: regularización (suavidad de la deformación); $L$ es un operador diferencial.
- $\Pi$: métrica de similitud. **[código]** en ANTsPy `'SyN'` usa información mutua de Mattes (TODO: confirmar con antspyx 0.6.3). La variante con correlación cruzada es `'SyNCC'`.

Transformación completa: $\phi = \phi_2^{-1}\!\left(\tfrac12\right) \circ \phi_1\!\left(\tfrac12\right)$.

**[código]** El Jacobiano se calcula solo sobre la **parte deformable** (`fwdtransforms[0]`), sin la afín previa.

---

## 3. Determinante Jacobiano

Si la deformación se escribe como $\phi(\mathbf{x}) = \mathbf{x} + \mathbf{u}(\mathbf{x})$, su matriz Jacobiana en 3D es:

$$\nabla\phi(\mathbf{x}) = \mathbf{I} + \nabla\mathbf{u}(\mathbf{x}) =
\begin{pmatrix}
1 + \partial_x u_x & \partial_y u_x & \partial_z u_x\\
\partial_x u_y & 1 + \partial_y u_y & \partial_z u_y\\
\partial_x u_z & \partial_y u_z & 1 + \partial_z u_z
\end{pmatrix}$$

$$J(\mathbf{x}) = \det\big(\nabla\phi(\mathbf{x})\big) \approx \frac{\text{volumen deformado}}{\text{volumen original}}$$

| Valor | Interpretación |
|---|---|
| $J > 1$ | Expansión local (ej. ventrículos) |
| $J = 1$ | Sin cambio |
| $0 < J < 1$ | Contracción local (atrofia) |
| $J \le 0$ | Plegamiento (no físico): QC lo marca como inversión topológica |

Biomarcadores **[código]**, sobre $\Omega = \{\mathbf{x} : J(\mathbf{x}) > 0.1\}$:

$$\texttt{J\_hipocampo\_mediano} = \operatorname{mediana}_{\mathbf{x}\in\Omega} J(\mathbf{x}) \quad \text{(⚠️ global, sin máscara hipocampal)}$$

$$\texttt{Pct\_Atrofia\_J085} = 100 \cdot \frac{\left|\{\mathbf{x}\in\Omega : J(\mathbf{x}) \le 0.85\}\right|}{|\Omega|}$$

---

## 4. Log-Jacobiano

$$\ell(\mathbf{x}) = \log J(\mathbf{x}), \qquad \text{[código]}\; \ell = \log\big(\max(J, 10^{-5})\big)$$

**Simetría:** duplicar y reducir a la mitad dan el mismo valor absoluto.

$$J = 2 \Rightarrow \ell = +0.693, \qquad J = 0.5 \Rightarrow \ell = -0.693$$

En cambio, en escala lineal: $J = 2$ está a $+1$ de 1, pero $J = 0.5$ está a solo $-0.5$.

- $\ell > 0$: expansión (🔵 azul en las figuras) · $\ell = 0$: sin cambio · $\ell < 0$: contracción (🔴 rojo).
- El umbral de atrofia equivalente es $\log 0.85 = -0.163$.

$$\texttt{Log\_J\_mediano} = \operatorname{mediana}_{\mathbf{x}\in\Omega}\, \ell(\mathbf{x})$$

---

## 5. Hippo_norm

$$\text{Hippo\_norm} = \frac{\text{TOTAL\_HIPPOCAMPUS\_VOLUME}}{\text{IntraCranialVol}}$$

Corrige por tamaño de cabeza: una persona con cabeza más grande tiene un hipocampo más grande sin que eso sea "menos atrofia". **[código]** `build_dataset_PLS_maestro.py`, con la primera sesión FreeSurfer válida.

---

## 6. z-score

$$z_{ij} = \frac{x_{ij} - \bar{x}_j}{s_j}, \qquad s_j = \sqrt{\frac{1}{n-1}\sum_{i=1}^{n}\left(x_{ij} - \bar{x}_j\right)^2}$$

Deja cada variable con media 0 y desviación 1, para que ninguna domine por sus unidades (mmHg vs. kg/m²). **[código]** Se aplica solo a las continuas (BMI, MAP, Hippo_norm, Centiloid) dentro de cada subgrupo grupo × sexo.

---

## 7. PLS conductual (McIntosh & Lobaugh, 2004; `pyls.behavioral_pls`)

Con $X \in \mathbb{R}^{n\times p}$ (sistémicas) e $Y \in \mathbb{R}^{n\times q}$ (cerebrales) estandarizadas:

**Matriz de correlación cruzada:**

$$R = \frac{1}{n-1}\, Y^\top X \quad \in \mathbb{R}^{q\times p}$$

**Descomposición en valores singulares:**

$$R = U\,S\,V^\top$$

- $V$ (columnas $\mathbf{v}_k$): pesos de X · $U$ (columnas $\mathbf{u}_k$): pesos de Y · $S = \operatorname{diag}(s_1 \ge s_2 \ge \dots)$.
- Cada par $(\mathbf{u}_k, \mathbf{v}_k)$ es una **variable latente (LV)**.

**Scores de cada sujeto:**

$$\mathbf{t}_k = X\mathbf{v}_k \;(\text{score X}), \qquad \mathbf{w}_k = Y\mathbf{u}_k \;(\text{score Y})$$

**Covarianza explicada:**

$$\%\,\text{cov}_k = 100\cdot\frac{s_k^2}{\sum_j s_j^2}$$

**Loadings** **[código]**: correlación de cada variable con el score del bloque opuesto.

$$\text{loading}^X_{jk} = \operatorname{corr}(\mathbf{x}_j, \mathbf{w}_k), \qquad \text{loading}^Y_{jk} = \operatorname{corr}(\mathbf{y}_j, \mathbf{t}_k)$$

El signo de una LV es arbitrario. **[código]** Se fija para que el loading de Centiloid sea positivo.

---

## 8. Test de permutación

Pregunta: ¿la LV $k$ es más fuerte de lo que se esperaría por azar?

1. Valor observado: $s_k$.
2. Se permutan las filas de $Y$ respecto de $X$ (se rompe la relación sujeto a sujeto) y se recalcula $s_k^{*(b)}$, para $b = 1,\dots,B$. **[código]** $B = 1000$, seed = 0.
3. Valor p:

$$p_k = \frac{1 + \#\{b : s_k^{*(b)} \ge s_k\}}{1 + B}$$

Con $B = 1000$, el p más chico posible es $1/1001 \approx 0.001$.

---

## 9. Bootstrap

Pregunta: ¿qué tan estable es cada loading o peso si cambia la muestra?

1. Se remuestrean $n$ sujetos **con reemplazo**, $b = 1,\dots,B$. **[código]** $B = 1000$, seed = 0; se descartan los remuestreos con alguna columna constante.
2. Se recalcula la SVD y se **alinea** con la solución original por rotación de Procrustes, porque la LV del remuestreo puede salir rotada o con el signo invertido:

$$U^{*\top} U_0 = A\,\Sigma\,C^\top \;\Rightarrow\; Q = A\,C^\top, \qquad U^{*}_{\text{alineado}} = U^{*} Q$$

3. **IC 95 % por percentiles [código]:**

$$\text{IC}_{95\%} = \left[\,q_{2.5}\!\left(\text{loading}^{*}\right),\; q_{97.5}\!\left(\text{loading}^{*}\right)\right]$$

Si el IC **no cruza 0**, el loading es estable (en las figuras PLS: rojo; no confundir con el rojo = contracción de las figuras de Jacobianos).

4. **Bootstrap ratio** (usado en `run_PLS_ModeloC.py`):

$$\text{BSR}_j = \frac{\text{peso}_j}{\operatorname{SE}_{\text{boot}}(\text{peso}_j)}$$

$|\text{BSR}| > 1.96$ equivale aproximadamente a $p < 0.05$, y $|\text{BSR}| > 2.58$ a $p < 0.01$.
