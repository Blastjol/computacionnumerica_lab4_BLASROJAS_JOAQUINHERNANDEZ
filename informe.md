# Informe Técnico — Laboratorio 4: Sistema Frontal de Junio de 2023 en el Maule

- **Estudiantes:** Blas Emilio Rojas Díaz · Joaquín Alonso Hernández Castro
- **Asignatura:** Computación Numérica (INF-321) — Ingeniería Civil Informática, Universidad Católica del Maule
- **Docentes:** Juan Manuel Cabezas Contardo · Pedro Pesante

---

## Pregunta 1 — Recuperar el dato perdido (Interpolación de Newton)

### 1.1 Tabla de diferencias divididas hasta orden 4

Con los $5$ nodos no equiespaciados $S = \{39, 42, 45, 51, 54\}\text{ h}$ y sus valores de lluvia acumulada en $[\text{mm}]$ extraídos de `data/lluvia_talca.csv`, se aplica la recurrencia:

$$f[x_i, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}$$

Por ejemplo, para el primer término de cada orden:
- $f[39, 42] = \frac{77.1000 - 74.4000}{42 - 39} = \frac{2.7000}{3} = 0.9000\text{ mm/h}$
- $f[39, 42, 45] = \frac{0.4333 - 0.9000}{45 - 39} = -0.0778\text{ mm/h}^2$
- $f[39, 42, 45, 51] = \frac{0.1778 - (-0.0778)}{51 - 39} = 0.0213\text{ mm/h}^3$
- $f[39, 42, 45, 51, 54] = \frac{-0.0145 - 0.0213}{54 - 39} = -0.0024\text{ mm/h}^4$

| $i$ | $t_i\ [\text{h}]$ | $f[t_i]\ [\text{mm}]$ | Orden 1 $[\text{mm/h}]$ | Orden 2 $[\text{mm/h}^2]$ | Orden 3 $[\text{mm/h}^3]$ | Orden 4 $[\text{mm/h}^4]$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 39 | 74.4000 | 0.9000 | -0.0778 | 0.0213 | -0.0024 |
| 1 | 42 | 77.1000 | 0.4333 | 0.1778 | -0.0145 | — |
| 2 | 45 | 78.4000 | 2.0333 | 0.0037 | — | — |
| 3 | 51 | 90.6000 | 2.0667 | — | — | — |
| 4 | 54 | 96.8000 | — | — | — | — |

**Interpretación:** El salto brusco en la diferencia de primer orden entre $t = 45\text{ h}$ y $t = 51\text{ h}$ ($2.0333\text{ mm/h}$ frente a $0.4333\text{ mm/h}$ en el tramo previo) refleja la intensificación de las precipitaciones durante la madrugada del 24 de junio.

### 1.2 Elección de fórmula de Newton y estimación de $P(48)$

- **Elección de fórmula:** Comparamos la distancia de $t = 48\text{ h}$ respecto a los extremos del conjunto $S$: $|48 - x_0| = |48 - 39| = 9\text{ h}$, mientras que $|48 - x_4| = |48 - 54| = 6\text{ h}$. Como $t = 48\text{ h}$ está más cerca de $x_4 = 54\text{ h}$, conviene emplear la **fórmula regresiva de Newton** (aunque en aritmética exacta ambos desarrollos representan exactamente el mismo polinomio).
- **Fórmula utilizada (regresiva):**

$$N_4(t) = f[x_4] + f[x_3,x_4](t-x_4) + f[x_2,x_3,x_4](t-x_4)(t-x_3) + f[x_1,x_2,x_3,x_4](t-x_4)(t-x_3)(t-x_2) + f[x_0,x_1,x_2,x_3,x_4](t-x_4)(t-x_3)(t-x_2)(t-x_1)$$

- **Reemplazo de valores en $t = 48\text{ h}$:**

$$N_4(48) = 96.8000 + 2.0667(-6) + 0.0037(-6)(-3) + (-0.0145)(-6)(-3)(3) + (-0.0024)(-6)(-3)(3)(6)$$

$$N_4(48) = 96.8000 - 12.4000 + 0.0667 - 0.7833 + 1.2267 = 82.9100\text{ mm}$$

*(Verificación con la fórmula progresiva: $N_4(48) = 74.4000 + 0.9000(9) - 0.0778(9)(6) + 0.0213(9)(6)(3) - 0.0024(9)(6)(3)(-3) = 82.9100\text{ mm}$).*

- **¿Cambiaría el resultado si usara la otra fórmula?** **No.** Por el teorema de unicidad del polinomio interpolante, existe un único polinomio de grado $\le 4$ que pasa por los $5$ puntos dados; las formas progresiva y regresiva son solo reordenamientos algebraicos del mismo polinomio y entregan idéntico resultado ($82.9100\text{ mm}$).

### 1.3 Estimación del error agregando $t = 57\text{ h}$

Incorporando el sexto nodo $x_5 = 57\text{ h}$ con $P(57) = 102.2000\text{ mm}$, se calcula la diferencia dividida de orden $5$:

$$f[39, 42, 45, 51, 54, 57] = 0.00017147\text{ mm/h}^5$$

- **Fórmula del error estimado:**

$$E_{\text{est}}(48) \approx f[x_0, x_1, x_2, x_3, x_4, x_5]\prod_{k=0}^{4}(48 - x_k)$$

- **Reemplazo de valores:**

$$E_{\text{est}}(48) = 0.00017147 \times (48 - 39)(48 - 42)(48 - 45)(48 - 51)(48 - 54) = 0.00017147 \times (9 \cdot 6 \cdot 3 \cdot (-3) \cdot (-6))$$

$$E_{\text{est}}(48) = 0.00017147 \times 2916.0000 = +0.5000\text{ mm}$$

**Interpretación:** El término de orden $5$ estima que la truncación del polinomio introduce un error del orden de $+0.5000\text{ mm}$ (menos de $1\text{ mm}$ sobre una lámina acumulada superior a $82\text{ mm}$).

### 1.4 Contraste con el dato real $P(48) = 82.4000\text{ mm}$ y análisis crítico

- **Cálculo de errores:**
  - **Error con signo:** $e = P_{\text{real}}(48) - N_4(48) = 82.4000 - 82.9100 = -0.5100\text{ mm}$.
  - **Error absoluto:** $|e| = |82.4000 - 82.9100| = 0.5100\text{ mm}$.
  - **Error relativo:** $e_{\text{rel}} = \frac{0.5100}{82.4000} \times 100\% = 0.6189\%$.
- **Comparación en magnitud y signo:** En **magnitud**, el error estimado ($0.5000\text{ mm}$) predice con notable exactitud el error real ($0.5100\text{ mm}$, apenas $0.0100\text{ mm}$ de diferencia). Sin embargo, en **signo** son opuestos ($+0.5000\text{ mm}$ estimado frente a $-0.5100\text{ mm}$ real): el polinomio de grado $4$ sobreestimó ligeramente la lluvia acumulada.
- **Hipótesis incumplida:** La fórmula teórica del resto $R_4(t) = \frac{P^{(5)}(\xi)}{5!}\prod (t - x_k)$ exige que $P(t)$ sea cinco veces continuamente derivable ($P \in C^5$) en el intervalo $[39, 57]$. La lluvia acumulada real es un fenómeno atmosférico discreto y no suave, con cambios abruptos de intensidad (pulsos convectivos) y derivadas discontinuas o altamente oscilantes entre intervalos, por lo que $P^{(5)}(\xi)$ no es constante ni suave.

---

## Pregunta 2 — ¿Cuándo y cuánto fue el peak de la crecida? (Vandermonde y Lagrange)

### 2.1 Sistema de Vandermonde $4 \times 4$ y resolución

Con $S = \{0, 1, 2, 3\}\text{ días}$ (22 al 25 de junio) y los caudales $Q(0) = 1072.9900$, $Q(1) = 3442.5000$, $Q(2) = 5481.7700$ y $Q(3) = 5210.9500\text{ m}^3/\text{s}$, planteamos $P_3(t) = a_3 t^3 + a_2 t^2 + a_1 t + a_0$:

$$\begin{bmatrix} 0 & 0 & 0 & 1 \\ 1 & 1 & 1 & 1 \\ 8 & 4 & 2 & 1 \\ 27 & 9 & 3 & 1 \end{bmatrix} \begin{bmatrix} a_3 \\ a_2 \\ a_1 \\ a_0 \end{bmatrix} = \begin{bmatrix} 1072.9900 \\ 3442.5000 \\ 5481.7700 \\ 5210.9500 \end{bmatrix}$$

Resolviendo mediante eliminación gaussiana con pivoteo parcial (`src/p2_vandermonde_lagrange.py`):

$$a_3 = -329.9750\text{ m}^3/(\text{s}\cdot\text{día}^3), \quad a_2 = 824.8050\text{ m}^3/(\text{s}\cdot\text{día}^2), \quad a_1 = 1874.6800\text{ m}^3/(\text{s}\cdot\text{día}), \quad a_0 = 1072.9900\text{ m}^3/\text{s}$$

$$P_3(t) = -329.9750\,t^3 + 824.8050\,t^2 + 1874.6800\,t + 1072.9900\ [\text{m}^3/\text{s}]$$

**Interpretación:** El coeficiente cúbico negativo ($a_3 = -329.9750$) captura la asimetría típica de un hidrograma de crecida: ascenso acelerado al inicio y desaceleración al acercarse al máximo.

### 2.2 Polinomio en forma de Lagrange y verificación en $t = 2.5\text{ días}$

- **Fórmula de Lagrange:**

$$P_3(t) = \sum_{i=0}^{3} Q(t_i)\,L_i(t), \qquad L_i(t) = \prod_{\substack{j=0 \\ j \neq i}}^{3} \frac{t - t_j}{t_i - t_j}$$

- **Evaluación de bases en $t = 2.5\text{ días}$:**
  - $L_0(2.5) = \frac{(2.5-1)(2.5-2)(2.5-3)}{(0-1)(0-2)(0-3)} = 0.0625$
  - $L_1(2.5) = \frac{(2.5-0)(2.5-2)(2.5-3)}{(1-0)(1-2)(1-3)} = -0.3125$
  - $L_2(2.5) = \frac{(2.5-0)(2.5-1)(2.5-3)}{(2-0)(2-1)(2-3)} = 0.9375$
  - $L_3(2.5) = \frac{(2.5-0)(2.5-1)(2.5-2)}{(3-0)(3-1)(3-2)} = 0.3125$

- **Reemplazo de valores:**
  - **Lagrange:** $P_3(2.5) = 1072.9900(0.0625) + 3442.5000(-0.3125) + 5481.7700(0.9375) + 5210.9500(0.3125) = 5758.8619\text{ m}^3/\text{s}$.
  - **Vandermonde:** $P_3(2.5) = -329.9750(2.5)^3 + 824.8050(2.5)^2 + 1874.6800(2.5) + 1072.9900 = 5758.8619\text{ m}^3/\text{s}$.

**Interpretación:** Ambos métodos entregan exactamente $5758.8619\text{ m}^3/\text{s}$ en $t = 2.5\text{ días}$, confirmando la equivalencia numérica de ambas representaciones polinomiales.

### 2.3 Derivada $P_3'(t) = 0$, elección de raíz física y fecha del peak

- **Derivación:**

$$P_3'(t) = 3(-329.9750)\,t^2 + 2(824.8050)\,t + 1874.6800 = -989.9250\,t^2 + 1649.6100\,t + 1874.6800 = 0$$

- **Reemplazo en la fórmula cuadrática:**

$$t = \frac{-1649.6100 \pm \sqrt{(1649.6100)^2 - 4(-989.9250)(1874.6800)}}{2(-989.9250)} = \frac{-1649.6100 \pm 3184.7259}{-1979.8500}$$

Se obtienen dos raíces: $t_1 = -0.7755\text{ días}$ y $t_2 = 2.4419\text{ días}$.
- **Elección de raíz física:** Se descarta $t_1 = -0.7755\text{ días}$ porque cae fuera del dominio de interpolación $[0, 3]\text{ días}$ (correspondería al 21 de junio antes de iniciarse el temporal). Se elige **$t^* = 2.4419\text{ días}$**.
- **Conversión a fecha y hora:** Como $t = 0$ es el 22 de junio a las 00:00 h, $2\text{ días}$ corresponden al 24 de junio a las 00:00 h, y $0.4419\text{ días} \times 24\text{ h/día} = 10.6061\text{ h} \approx 10\text{ h } 36\text{ min}$, es decir, el **24 de junio de 2023 a las 10:36 h**.
- **Caudal máximo:**

$$P_3(2.4419) = -329.9750(2.4419)^3 + 824.8050(2.4419)^2 + 1874.6800(2.4419) + 1072.9900 = 5764.2986\text{ m}^3/\text{s}$$

**Interpretación:** El modelo cúbico estima que el río Maule alcanzó un peak instantáneo de $5764.2986\text{ m}^3/\text{s}$ cerca de las 10:36 h del 24 de junio, superando en $282.5286\text{ m}^3/\text{s}$ el promedio diario de ese día ($5481.7700\text{ m}^3/\text{s}$).

### 2.4 Comparación con polinomio cuadrático en $S = \{1, 2, 3\}$

Con los 3 nodos $S = \{1, 2, 3\}$, el polinomio cuadrático interpolante es:

$$P_2(t) = -1155.0450\,t^2 + 5504.4050\,t - 906.8600\ [\text{m}^3/\text{s}]$$

Derivando e igualando a cero ($P_2'(t) = -2310.0900\,t + 5504.4050 = 0$):
- **Instante del peak cuadrático:** $t_2^* = \frac{5504.4050}{2310.0900} = 2.3828\text{ días}$ (**24 de junio de 2023 a las 09:11 h**).
- **Caudal máximo cuadrático:** $P_2(2.3828) = 5650.9958\text{ m}^3/\text{s}$.

| Modelo polinomial | Nodos utilizados | Instante $t^*\ [\text{días}]$ | Fecha y hora estimada | Caudal peak $[\text{m}^3/\text{s}]$ | Tipo de cálculo |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Cúbico $P_3(t)$ | $\{0, 1, 2, 3\}$ | 2.4419 | 24 jun 2023, 10:36 h | 5764.2986 | Interpolación ($t^* \in [0, 3]$) |
| Cuadrático $P_2(t)$ | $\{1, 2, 3\}$ | 2.3828 | 24 jun 2023, 09:11 h | 5650.9958 | Interpolación ($t^* \in [1, 3]$) |

**Interpretación:** Ambos cálculos son **interpolaciones** porque tanto $2.4419\text{ días}$ como $2.3828\text{ días}$ están dentro del rango de sus respectivos nodos. El modelo cúbico predice un peak $113.3028\text{ m}^3/\text{s}$ mayor y $1\text{ h } 25\text{ min}$ más tarde que la parábola simétrica, porque incorpora la pendiente de entrada desde $t = 0$.

---

## Pregunta 3 — Tasas de variación (Diferenciación numérica)

### 3.1 Intensidad de lluvia $P'(t)$ con fórmula central de 3 puntos ($h = 3\text{ h}$)

- **Fórmula utilizada:**

$$P'(t) \approx \frac{P(t + h) - P(t - h)}{2h}, \qquad \text{con } h = 3\text{ h } (2h = 6\text{ h})$$

- **Reemplazo de valores:**
  - $P'(6) = \frac{P(9) - P(3)}{6} = \frac{23.6000 - 1.4000}{6} = 3.7000\text{ mm/h}$
  - $P'(18) = \frac{P(21) - P(15)}{6} = \frac{53.0000 - 36.7000}{6} = 2.7167\text{ mm/h}$
  - $P'(30) = \frac{P(33) - P(27)}{6} = \frac{70.7000 - 55.8000}{6} = 2.4833\text{ mm/h}$
  - $P'(54) = \frac{P(57) - P(51)}{6} = \frac{102.2000 - 90.6000}{6} = 1.9333\text{ mm/h}$
  - $P'(78) = \frac{P(81) - P(75)}{6} = \frac{149.7000 - 122.7000}{6} = 4.5000\text{ mm/h}$

| $t\ [\text{h}]$ | 6 | 18 | 30 | 54 | 78 |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $P'(t)\ [\text{mm/h}]$ | 3.7000 | 2.7167 | 2.4833 | 1.9333 | **4.5000** |

**Interpretación:** Según la ventana de $h = 3\text{ h}$, la lluvia más intensa ocurrió en **$t = 78\text{ h}$** (25 de junio a las 06:00 h) con **$4.5000\text{ mm/h}$**, coincidiendo con el paso del núcleo convectivo del río atmosférico.

### 3.2 Cálculo de $P'(78)$ con $h = 1\text{ h}$ y comparación con $h = 3\text{ h}$

Usando los datos horarios adicionales $P(77) = 141.5000\text{ mm}$ y $P(79) = 148.7000\text{ mm}$ con $h = 1\text{ h}$:

$$P'(78) \approx \frac{P(79) - P(77)}{2(1)} = \frac{148.7000 - 141.5000}{2} = 3.6000\text{ mm/h}$$

- **Comparación y justificación:** El valor con $h = 1\text{ h}$ ($3.6000\text{ mm/h}$) es $0.9000\text{ mm/h}$ menor que el obtenido con $h = 3\text{ h}$ ($4.5000\text{ mm/h}$). **Representa mejor la intensidad instantánea a las 06:00 del 25 de junio la estimación con $h = 1\text{ h}$**, porque el error de truncamiento de la fórmula central es $\mathcal{O}(h^2)$ (9 veces menor que con $h = 3\text{ h}$) y evita promediar el aguacero extremo ocurrido entre las 03:00 y las 05:00 h ($P(77) - P(75) = 18.8\text{ mm}$ en $2\text{ h}$).

### 3.3 Conversión de la mayor intensidad del inciso 1 a $\text{m}^3/\text{h}$ sobre Talca

Con $i_{\max} = 4.5000\text{ mm/h} = 0.0045\text{ m/h}$ y superficie $A = 232\text{ km}^2 = 232 \times 10^6\text{ m}^2$:

$$Q_{\text{lluvia}} = (4.5000\text{ mm/h}) \times \left(0.001\ \frac{\text{m}}{\text{mm}}\right) \times \left(232 \times 10^6\text{ m}^2\right) = 1,044,000.0000\text{ m}^3/\text{h}$$

**Interpretación:** En el momento más crítico del temporal caían sobre la comuna de Talca **$1,044,000.0000\text{ m}^3/\text{h}$** (equivalentes a $290.0000\text{ m}^3/\text{s}$ de agua lluvia).

### 3.4 Tasa de variación del caudal $Q'(t)$ con $h = 1\text{ día}$

- **Fórmula utilizada:** $Q'(t) \approx \frac{Q(t+1) - Q(t-1)}{2(1)}$ en $[(\text{m}^3/\text{s})/\text{día}]$.
- **Reemplazo de valores:**
  - $Q'(1) = \frac{5481.7700 - 1072.9900}{2} = +2204.3900\ (\text{m}^3/\text{s})/\text{día}$
  - $Q'(2) = \frac{5210.9500 - 3442.5000}{2} = +884.2250\ (\text{m}^3/\text{s})/\text{día}$
  - $Q'(3) = \frac{3530.8300 - 5481.7700}{2} = -975.4700\ (\text{m}^3/\text{s})/\text{día}$
  - $Q'(4) = \frac{2414.4600 - 5210.9500}{2} = -1398.2450\ (\text{m}^3/\text{s})/\text{día}$
  - $Q'(5) = \frac{1980.5300 - 3530.8300}{2} = -775.1500\ (\text{m}^3/\text{s})/\text{día}$
  - $Q'(6) = \frac{1658.5900 - 2414.4600}{2} = -377.9350\ (\text{m}^3/\text{s})/\text{día}$
  - $Q'(7) = \frac{1457.8100 - 1980.5300}{2} = -261.3600\ (\text{m}^3/\text{s})/\text{día}$

| $t\ [\text{días}]$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $Q'(t)\ [(\text{m}^3/\text{s})/\text{día}]$ | +2204.3900 | +884.2250 | -975.4700 | -1398.2450 | -775.1500 | -377.9350 | -261.3600 |

**Interpretación y relación con P2:**
- El río **subió más rápido** el día **$t = 1$ (23 de junio)** a razón de **$+2204.3900\ (\text{m}^3/\text{s})/\text{día}$**.
- El río **bajó más rápido** el día **$t = 4$ (26 de junio)** a razón de **$-1398.2450\ (\text{m}^3/\text{s})/\text{día}$**.
- $Q'(t)$ **cambia de signo entre $t = 2\text{ días}$ ($+884.2250$) y $t = 3\text{ días}$ ($-975.4700$)**; por el teorema de Bolzano, la derivada se anula ($Q'(t^*) = 0$) en un punto interior de $(2, 3)$, lo que coincide plenamente con el peak $t^* = 2.4419\text{ días}$ hallado en la Pregunta 2.

---

## Pregunta 4 — ¿Cuántos metros cúbicos evacuó el Maule? (Integración de Newton-Cotes)

Con $13$ nodos ($t = 0, 1, \dots, 12\text{ días}$) y paso $h = 1\text{ día} = 86,400\text{ s}$, dividimos el resultado en $\text{m}^3$ por $10^6$ para expresarlo en millones de $\text{m}^3$ ($\text{Mm}^3$).

### 4.1 Regla del Trapecio (12 tramos)

- **Fórmula:** $V_{\text{Trap}} = \frac{h}{2}\left[Q(0) + 2\sum_{i=1}^{11} Q(i) + Q(12)\right]$
- **Reemplazo:**

$$V_{\text{Trap}} = \frac{86400}{2}\left[1072.9900 + 2(28,399.9400) + 1488.3600\right] = 43200 \times 61,394.7500 = 2,652,254,940.0000\text{ m}^3 = 2652.2549\text{ Mm}^3$$

**Interpretación:** La aproximación lineal por tramos subestima ligeramente la curvatura cóncava del peak de crecida, entregando $2652.2549\text{ Mm}^3$.

### 4.2 Regla de Simpson $1/3$ (6 bloques de 2 tramos)

- **Fórmula:** $V_{S1/3} = \frac{h}{3}\sum_{k=0}^{5}\left[Q(2k) + 4Q(2k+1) + Q(2k+2)\right]$
- **Reemplazo:**

$$V_{S1/3} = \frac{86400}{3}\left[1072.9900 + 4(16,283.3900) + 2(12,673.4400) + 1488.3600\right] = 28800 \times 92,573.9300 = 2666.1292\text{ Mm}^3$$

**Interpretación:** Al ajustar parábolas por pares de días, Simpson $1/3$ captura mejor la cresta del hidrograma, sumando $13.8743\text{ Mm}^3$ adicionales respecto del Trapecio.

### 4.3 Regla de Simpson $3/8$ (4 bloques de 3 tramos)

- **Fórmula:** $V_{S3/8} = \frac{3h}{8}\sum_{k=0}^{3}\left[Q(3k) + 3Q(3k+1) + 3Q(3k+2) + Q(3k+3)\right]$
- **Reemplazo:**

$$V_{S3/8} = \frac{3(86400)}{8}\left[1072.9900 + 3(24,028.0800) + 3(17,915.0500) + 2(6817.4300) + 1488.3600\right] = 2666.2148\text{ Mm}^3$$

**Interpretación:** Al compartir el mismo orden de exactitud $\mathcal{O}(h^4)$ que Simpson $1/3$, Simpson $3/8$ entrega un volumen prácticamente idéntico ($2666.2148\text{ Mm}^3$, diferencia $< 0.004\%$).

### 4.4 Fórmula cerrada de Newton-Cotes de $n = 4$ / Boole (3 bloques de 4 tramos)

- **Fórmula:** $V_{NC4} = \frac{2h}{45}\sum_{k=0}^{2}\left[7Q(4k) + 32Q(4k+1) + 12Q(4k+2) + 32Q(4k+3) + 7Q(4k+4)\right]$
- **Reemplazo:**

$$V_{NC4} = \frac{2(86400)}{45}\left[3840 \times \sum_{\text{bloques}} \text{pesos}\right] = 3840 \times 692,698.7800 = 2659.9633\text{ Mm}^3$$

**Interpretación:** El polinomio de grado $4$ en cada bloque de $4$ días interpola entre los tramos abruptos y entrega $2659.9633\text{ Mm}^3$ (a menos de $0.24\%$ de Simpson).

### 4.5 Exceso de volumen por temporal y comparación con el embalse Colbún

- **Volumen base sin temporal ($Q_{\text{base}} = 268.1500\text{ m}^3/\text{s}$ durante $12\text{ días}$):**

$$V_{\text{base}} = 268.1500\text{ m}^3/\text{s} \times 12\text{ días} \times 86,400\text{ s/día} = 278,017,920.0000\text{ m}^3 = 278.0179\text{ Mm}^3$$

- **Exceso evacuado (usando Simpson $1/3$):**

$$V_{\text{exceso}} = V_{S1/3} - V_{\text{base}} = 2666.1292 - 278.0179 = 2388.1113\text{ Mm}^3$$

- **Porcentaje respecto a la capacidad del embalse Colbún ($1544.0000\text{ Mm}^3$):**

$$\text{Porcentaje} = \frac{2388.1113}{1544.0000} \times 100\% = 154.6704\%$$

| Regla / Concepto | Bloques / Tramos | Volumen $[\text{Mm}^3]$ | Observación |
| :--- | :---: | :---: | :--- |
| Trapecio compuesto | 12 tramos | 2652.2549 | Orden $\mathcal{O}(h^2)$ |
| Simpson $1/3$ | 6 bloques ($[0,2]\dots[10,12]$) | 2666.1292 | Orden $\mathcal{O}(h^4)$ |
| Simpson $3/8$ | 4 bloques ($[0,3]\dots[9,12]$) | 2666.2148 | Orden $\mathcal{O}(h^4)$ |
| Newton-Cotes $n = 4$ | 3 bloques ($[0,4]\dots[8,12]$) | 2659.9633 | Orden $\mathcal{O}(h^6)$ |
| Volumen base sin temporal | 12 días a $268.15\text{ m}^3/\text{s}$ | 278.0179 | Caudal pre-temporal ($t=-1$) |
| **Exceso por temporal** | $V_{S1/3} - V_{\text{base}}$ | **2388.1113** | **Equivale al $154.6704\%$ de Colbún** |

**Interpretación:** El volumen extraordinario generado solo por la crecida ($2388.1113\text{ Mm}^3$) superó en más de una vez y media ($154.6704\%$) la capacidad máxima total del embalse Colbún ($1544.0000\text{ Mm}^3$).

---

## Pregunta 5 — Metros cúbicos llovidos sobre Talca y análisis crítico

### 5.1 Volumen total llovido sobre la comuna de Talca y piscinas olímpicas

Con $P(96) = 155.8000\text{ mm} = 0.1558\text{ m}$ y superficie $A = 232\text{ km}^2 = 232,000,000\text{ m}^2$:

$$V_{\text{Talca}} = 155.8000\text{ mm} \times 0.001\ \frac{\text{m}}{\text{mm}} \times 232,000,000\text{ m}^2 = 36,145,600.0000\text{ m}^3\ (36.1456\text{ Mm}^3)$$

$$\text{Piscinas olímpicas} = \frac{36,145,600.0000\text{ m}^3}{2,500.0000\text{ m}^3/\text{piscina}} = 14,458.2400\text{ piscinas}$$

**Interpretación:** Durante los 4 días del sistema frontal cayeron $36,145,600.0000\text{ m}^3$ de agua sobre el territorio comunal de Talca, suficientes para llenar $14,458.2400$ piscinas olímpicas.

### 5.2 Lluvia diaria del 23 y 24 de junio con $P(48)$ estimado vs. real

Sabiendo que $P(24) = 54.6000\text{ mm}$ y $P(72) = 114.8000\text{ mm}$:
- **Con $P(48)_{\text{est}} = 82.9100\text{ mm}$ (Pregunta 1.2):**
  - Lluvia 23 de junio: $P(48)_{\text{est}} - P(24) = 82.9100 - 54.6000 = 28.3100\text{ mm}$.
  - Lluvia 24 de junio: $P(72) - P(48)_{\text{est}} = 114.8000 - 82.9100 = 31.8900\text{ mm}$.
- **Con $P(48)_{\text{real}} = 82.4000\text{ mm}$ (respaldo):**
  - Lluvia 23 de junio: $P(48)_{\text{real}} - P(24) = 82.4000 - 54.6000 = 27.8000\text{ mm}$ (**cambia en $-0.5100\text{ mm}$**).
  - Lluvia 24 de junio: $P(72) - P(48)_{\text{real}} = 114.8000 - 82.4000 = 32.4000\text{ mm}$ (**cambia en $+0.5100\text{ mm}$**).

**Interpretación:** Como la suma de ambos días $P(72) - P(24) = 60.2000\text{ mm}$ es fija, el error de $+0.5100\text{ mm}$ en $P(48)$ se transfiere con igual magnitud y signo opuesto entre el 23 y el 24 de junio.

### 5.3 Relación con el Teorema Fundamental del Cálculo (Preguntas 3 y 4)

Por el **Teorema Fundamental del Cálculo**, dado que la intensidad $i(t) = P'(t)$ es la derivada temporal de la lluvia acumulada, su integral definida en $[0, 96]$ recupera exactamente el incremento total acumulado:

$$\int_{0}^{96} i(t)\,dt = \int_{0}^{96} P'(t)\,dt = P(96) - P(0) = 155.8000 - 0.0000 = 155.8000\text{ mm}$$

Esto conecta directamente la **Pregunta 3** (donde diferenciamos $P(t)$ para obtener la tasa instantánea $i(t) = P'(t)$) con la **Pregunta 4** (donde realizamos el proceso inverso: integrar una tasa de flujo $Q(t)$ en el tiempo para obtener el volumen total acumulado $V = \int Q(t)\,dt$).

### 5.4 Confiabilidad de los volúmenes de la Pregunta 4

Las reglas de **Simpson ($1/3$ y $3/8$, $\approx 2666.13\text{–}2666.21\text{ Mm}^3$)** son las más confiables. Aunque Newton-Cotes $n=4$ tiene menor error asintótico teórico ($\mathcal{O}(h^6)$ frente a $\mathcal{O}(h^4)$), los polinomios de grado $4$ en bloques de $4$ días son más sensibles a oscilaciones en datos hidrométricos con quiebres bruscos, mientras que el Trapecio ($\mathcal{O}(h^2)$) subestima la curvatura del peak. Además, dado que la Tabla 2 contiene **promedios diarios** (que ya suavizan las variaciones horarias reales del río), el ajuste parabólico/cúbico local de Simpson equilibra estabilidad y precisión sin sobreajustar.

---

## Prompts utilizados

| $\text{N}^\circ$ | Pregunta e inciso | Herramienta y modelo | Prompt (textual) | Qué usó de la respuesta | Cómo lo verificó |
| :---: | :---: | :---: | :--- | :--- | :--- |
| 1 | General / Estructura | Gemini (Google) | *"Hola, estoy ordenando las carpetas para mi entrega del Lab 4. Según la rúbrica, ¿qué archivos mínimos debería tener y qué conviene poner en el `.gitignore` para no subir cosas innecesarias?"* | Guía para organizar las carpetas `data/`, `src/` y `results/`, y qué excluir en `.gitignore` (entornos virtuales y archivos temporales). | Se comprobó que todos los archivos exigidos por la rúbrica (`README.md`, `informe.md`, `data/`, `src/`, `results/`) existieran y que los scripts corrieran en un entorno limpio. |
| 2 | P1.1 – P1.4 | Gemini (Google) | *"Estoy haciendo la interpolación de Newton en Python para los datos de lluvia y me enredo un poco con los índices de la tabla de diferencias divididas cuando los datos no están a la misma distancia. ¿Me explicas cómo armar ese ciclo paso a paso?"* | Lógica de índices para construir la tabla de diferencias divididas y cómo evaluar tanto la forma progresiva como la regresiva en $t = 48$. | Se verificó manualmente cada diferencia dividida de la tabla y se comprobó que ambas fórmulas entregan exactamente $82.9100\text{ mm}$ y que $82.4000 - 82.9100 = -0.5100\text{ mm}$. |
| 3 | P2.1 – P2.4 | Gemini (Google) | *"Para la Pregunta 2 tengo que resolver un sistema de $4\times 4$ sin usar funciones automáticas de NumPy. ¿Cómo evito errores si me queda un cero en la diagonal al hacer eliminación gaussiana, y cómo compruebo después que me da lo mismo que con Lagrange?"* | Recomendación de intercambiar filas (pivoteo parcial) para evitar divisiones por cero y cómo evaluar el polinomio de Lagrange en $t=2.5$ para comparar. | Se contrastó el vector de coeficientes contra `np.linalg.solve` (diferencia $< 10^{-12}$), se verificó $P_3(2.5) = 5758.8619\text{ m}^3/\text{s}$ en ambas formas y se evaluó $P_3'(2.4419) \approx 0$. |
| 4 | P3.1 – P3.4 y P4.1 – P4.5 | Gemini (Google) | *"En las preguntas 3 y 4 tengo que aplicar fórmulas por tramos (como Trapecio, Simpson y bloques de 4). ¿Cómo me recomiendas recorrer los datos en Python para no saltarme ningún día ni repetir puntos entre bloques?"* | Idea de avanzar el ciclo según el tamaño de cada bloque (`range(0, n, k)`) y recordatorio de multiplicar por $86.400\text{ s}$ para pasar de días a segundos. | Se recalcularon manualmente las derivadas puntuales ($P'(78)=4.5000\text{ mm/h}$ y $3.6000\text{ mm/h}$) y se verificó que los pesos de cada bloque de Newton-Cotes suman $1$ multiplicado por el ancho del bloque. |
| 5 | P5.1 – P5.4 e informe | Gemini (Google) | *"Ya tengo listos los cálculos de la Pregunta 5. ¿Qué gráfico se ve más claro para comparar la lluvia del 23 y 24 de junio, y qué debería tener en cuenta al explicar cuál volumen de la Pregunta 4 es más confiable?"* | Sugerencia de usar un gráfico de barras comparativo para los dos días y pauta para comparar los métodos de integración considerando que los datos son promedios diarios. | **Limitación detectada en la IA:** la IA sugirió inicialmente evaluar la confiabilidad solo por la precisión teórica de cada fórmula; se corrigió el análisis incorporando que la Tabla 2 contiene promedios diarios (no mediciones instantáneas) y que en `P1.4` el signo del error estimado ($+0.5000\text{ mm}$) difiere del real ($-0.5100\text{ mm}$) por no cumplirse $P \in C^5$. |
