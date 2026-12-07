import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def cargar_lluvia(ruta_csv: Path) -> dict[int, float]:
    datos: dict[int, float] = {}
    with ruta_csv.open(mode="r", encoding="utf-8") as f:
        lector = csv.DictReader(f)
        for fila in lector:
            t = int(fila["t_h"])
            valor = fila["P_mm"].strip()
            if valor != "":
                datos[t] = float(valor)
    return datos


def diferencias_divididas(x: list[float], y: list[float]) -> list[list[float]]:
    """Construye la tabla de diferencias divididas de Newton desde cero."""
    n = len(x)
    tabla = [[0.0] * n for _ in range(n)]
    for i in range(n):
        tabla[i][0] = y[i]

    for j in range(1, n):
        for i in range(n - j):
            tabla[i][j] = (tabla[i + 1][j - 1] - tabla[i][j - 1]) / (x[i + j] - x[i])
    return tabla


def evaluar_newton_progresivo(x: list[float], tabla: list[list[float]], t: float) -> float:
    """Evalúa N(t) desde x_0 hacia adelante (orden 0 a n-1)."""
    n = len(x)
    resultado = tabla[0][0]
    producto = 1.0
    for k in range(1, n):
        producto *= (t - x[k - 1])
        resultado += tabla[0][k] * producto
    return resultado


def evaluar_newton_regresivo(x: list[float], tabla: list[list[float]], t: float) -> float:
    """Evalúa N(t) desde x_{n-1} hacia atrás (orden 0 a n-1)."""
    n = len(x)
    resultado = tabla[n - 1][0]
    producto = 1.0
    for k in range(1, n):
        producto *= (t - x[n - k])
        resultado += tabla[n - 1 - k][k] * producto
    return resultado


def main() -> None:
    raiz = Path(__file__).resolve().parent.parent
    datos = cargar_lluvia(raiz / "data" / "lluvia_talca.csv")
    carpeta_res = raiz / "results"
    carpeta_res.mkdir(parents=True, exist_ok=True)

    # P1.1: 5 nodos S = {39, 42, 45, 51, 54}
    nodos_4 = [39.0, 42.0, 45.0, 51.0, 54.0]
    valores_4 = [datos[int(t)] for t in nodos_4]
    tabla_4 = diferencias_divididas(nodos_4, valores_4)

    print("=== P1.1: TABLA DE DIFERENCIAS DIVIDIDAS (ORDEN 4) ===")
    encabezado = f"{'i':>2} | {'t_i [h]':>7} | {'f[t_i]':>10} | {'Orden 1':>11} | {'Orden 2':>11} | {'Orden 3':>11} | {'Orden 4':>11}"
    print(encabezado)
    print("-" * len(encabezado))
    for i in range(len(nodos_4)):
        cols = [f"{tabla_4[i][j]:11.6f}" if j < len(nodos_4) - i else " " * 11 for j in range(1, 5)]
        print(f"{i:2d} | {nodos_4[i]:7.1f} | {tabla_4[i][0]:10.4f} | " + " | ".join(cols))

    # P1.2: Evaluación en t = 48 (progresivo vs regresivo)
    t_obj = 48.0
    p48_prog = evaluar_newton_progresivo(nodos_4, tabla_4, t_obj)
    p48_reg = evaluar_newton_regresivo(nodos_4, tabla_4, t_obj)

    print("\n=== P1.2: ESTIMACIÓN DE P(48) ===")
    print(f"Distancia |48 - x_0| = {abs(t_obj - nodos_4[0]):.1f} h vs |48 - x_4| = {abs(t_obj - nodos_4[-1]):.1f} h")
    print(f"N_4(48) progresivo : {p48_prog:.4f} mm")
    print(f"N_4(48) regresivo  : {p48_reg:.4f} mm")
    print(f"Diferencia absoluta: {abs(p48_prog - p48_reg):.4e} mm")

    # P1.3: Agregar t = 57 y estimar error con orden 5
    nodos_5 = [39.0, 42.0, 45.0, 51.0, 54.0, 57.0]
    valores_5 = [datos[int(t)] for t in nodos_5]
    tabla_5 = diferencias_divididas(nodos_5, valores_5)
    f_ord5 = tabla_5[0][5]
    prod_nodos = 1.0
    for xk in nodos_4:
        prod_nodos *= (t_obj - xk)
    error_estimado = f_ord5 * prod_nodos

    print("\n=== P1.3: ERROR ESTIMADO CON NODO ADICIONAL t = 57 ===")
    print(f"Diferencia dividida f[x0,...,x5] = {f_ord5:.8f}")
    print(f"Producto (48-39)(48-42)(48-45)(48-51)(48-54) = {prod_nodos:.4f} h^5")
    print(f"Error estimado E_est = {error_estimado:.4f} mm")

    # P1.4: Comparación con respaldo real P(48) = 82.4 mm
    p48_real = 82.4
    error_real = p48_real - p48_prog
    error_abs = abs(error_real)
    error_rel_pct = (error_abs / p48_real) * 100.0

    print("\n=== P1.4: CONTRASTE CON DATO REAL P(48) = 82.4 mm ===")
    print(f"Valor real respaldo : {p48_real:.4f} mm")
    print(f"Error con signo (P_real - P_est): {error_real:.4f} mm")
    print(f"Error absoluto      : {error_abs:.4f} mm")
    print(f"Error relativo      : {error_rel_pct:.4f} %")

    with (carpeta_res / "p1_resultados.txt").open(mode="w", encoding="utf-8") as f:
        f.write("PREGUNTA 1 - INTERPOLACIÓN DE NEWTON (ORDEN 4)\n")
        f.write(f"P(48) estimado (progresivo): {p48_prog:.4f} mm\n")
        f.write(f"P(48) estimado (regresivo) : {p48_reg:.4f} mm\n")
        f.write(f"f[x0,...,x5] (con t=57)    : {f_ord5:.8f}\n")
        f.write(f"Error estimado E_est       : {error_estimado:.4f} mm\n")
        f.write(f"P(48) real (respaldo)      : {p48_real:.4f} mm\n")
        f.write(f"Error real (P_real - P_est): {error_real:.4f} mm\n")
        f.write(f"Error absoluto             : {error_abs:.4f} mm\n")
        f.write(f"Error relativo             : {error_rel_pct:.4f} %\n")

    t_grid = np.linspace(39.0, 54.0, 200)
    p_grid = [evaluar_newton_progresivo(nodos_4, tabla_4, float(tg)) for tg in t_grid]
    plt.figure(figsize=(8, 4.5))
    plt.plot(t_grid, p_grid, label="Polinomio de Newton N4(t)", color="navy")
    plt.scatter(nodos_4, valores_4, color="teal", zorder=5, label="Nodos S = {39, 42, 45, 51, 54}")
    plt.scatter([48.0], [p48_prog], color="darkorange", marker="s", s=70, zorder=6, label=f"Estimado N4(48) = {p48_prog:.4f} mm")
    plt.scatter([48.0], [p48_real], color="crimson", marker="^", s=70, zorder=6, label=f"Real respaldo = {p48_real:.4f} mm")
    plt.title("Reconstrucción de lluvia acumulada en Talca (t = 48 h)")
    plt.xlabel("Tiempo t [h]")
    plt.ylabel("Lluvia acumulada P(t) [mm]")
    plt.grid(True, linestyle="--", alpha=0.5)
    plt.legend()
    plt.tight_layout()
    plt.savefig(carpeta_res / "p1_interpolacion_newton.png", dpi=150)
    plt.close()


if __name__ == "__main__":
    main()