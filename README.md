# Laboratorio 4 — Métodos Numéricos Aplicados al Sistema Frontal de junio 2023 en el Maule

- **Estudiantes:** Blas Emilio Rojas Díaz y Joaquín Alonso Hernández Castro.
- **Asignatura:** Computación Numérica (INF-321) — Sección 1, Ingeniería Civil Informática, Universidad Católica del Maule.
- **Docentes:** Juan Manuel Cabezas Contardo · Pedro Pesante.

## Descripción del problema y de los datos

Este proyecto aplica técnicas de interpolación polinomial, diferenciación numérica e integración de Newton-Cotes para analizar el evento hidrometeorológico ocurrido en la Región del Maule entre el 22 y el 26 de junio de 2023. Se trabaja con dos registros reales almacenados en `data/`:
- `data/lluvia_talca.csv`: precipitación acumulada $P(t)$ en $[\text{mm}]$ cada $3\text{ h}$ durante $96\text{ h}$ en Talca ($33$ lecturas desde las 00:00 del 22 de junio, con dato faltante en $t = 48\text{ h}$).
- `data/caudal_maule.csv`: caudal medio diario $Q(t)$ en $[\text{m}^3/\text{s}]$ del río Maule cerca de Constitución durante $31$ días (del 15 de junio al 15 de julio de 2023, tomando $t = 0$ en el 22 de junio).

## Estructura del repositorio

```text
computacionnumerica_lab4_BLASROJAS_JOAQUINHERNANDEZ/
├── README.md                       # Guía de ejecución, estructura y descripción del proyecto
├── informe.md                      # Desarrollo matemático, tablas, respuestas e historial de IA
├── requirements.txt                # Dependencias necesarias con versiones mínimas
├── .gitignore                      # Exclusión de entorno virtual y archivos temporales
├── data/
│   ├── lluvia_talca.csv            # Registro pluviométrico de Talca (Tabla 1)
│   └── caudal_maule.csv            # Registro fluviométrico del río Maule (Tabla 2)
├── src/
│   ├── p1_newton.py                # P1: Interpolación de Newton y reconstrucción de P(48)
│   ├── p2_vandermonde_lagrange.py  # P2: Vandermonde, Lagrange y cálculo del peak de crecida
│   ├── p3_derivacion.py            # P3: Derivación numérica central de 3 puntos para P'(t) y Q'(t)
│   ├── p4_integracion.py           # P4: Integración por bloques de Newton-Cotes y comparación con Colbún
│   └── p5_volumenes.py             # P5: Volúmenes llovidos sobre Talca y análisis diario
└── results/                        # Archivos de texto y gráficos generados al ejecutar src/
```

## Cómo ejecutar

- **Versión de Python recomendada:** Python `3.10` o superior (`3.11` utilizado en desarrollo).
- **Instalación de dependencias:**

```bash
python -m venv .venv

# Windows (PowerShell)
.\.venv\Scripts\Activate.ps1

# Linux / macOS
source .venv/bin/activate

pip install -r requirements.txt
```

- **Comandos para ejecutar cada script desde la raíz del repositorio:**

```bash
python src/p1_newton.py
python src/p2_vandermonde_lagrange.py
python src/p3_derivacion.py
python src/p4_integracion.py
python src/p5_volumenes.py
```

Cada ejecución guarda automáticamente sus resultados numéricos (`.txt`) y gráficos (`.png`) en la carpeta `results/`.

## Herramientas de IA utilizadas

- **Gemini (Google):** utilizada como apoyo para estructurar los scripts en Python, revisar la redacción técnica y verificar el formato de tablas en `informe.md` (el detalle de cada prompt y su verificación se documenta al final de `informe.md`).
