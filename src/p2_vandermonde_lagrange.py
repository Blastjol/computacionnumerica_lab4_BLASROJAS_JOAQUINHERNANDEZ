import csv
import math
from datetime import datetime, timedelta
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def cargar_caudal(ruta_csv: Path) -> dict[int, float]:
    datos: dict[int, float] = {}
    with ruta_csv.open(mode="r", encoding="utf-8") as f:
        lector = csv.DictReader(f)
        for fila in lector:
            datos[int(fila["t_dias"])] = float(fila["Q_m3s"])
    return datos


def resolver_gauss_pivoteo(A_in: list[list[float]], b_in: list[float]) -> list[float]:
    """Resuelve AX = B por eliminación gaussiana con pivoteo parcial desde cero."""
    n = len(b_in)
    A = [fila[:] for fila in A_in]
    b = b_in[:]

    for k in range(n - 1):
        pivote = max(range(k, n), key=lambda i: abs(A[i][k]))
        if pivote != k:
            A[k], A[pivote] = A[pivote], A[k]
            b[k], b[pivote] = b[pivote], b[k]
        for i in range(k + 1, n):
            m = A[i][k] / A[k][k]
            for j in range(k + 1, n):
                A[i][j] -= m * A[k][j]
            b[i] -= m * b[k]

    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        suma = sum(A[i][j] * x[j] for j in range(i + 1, n))
        x[i] = (b[i] - suma) / A[i][i]
    return x


def evaluar_lagrange(x_nodos: list[float], y_nodos: list[float], t: float) -> tuple[float, list[float]]:
    """Evalúa el polinomio interpolante de Lagrange en t y retorna los L_i(t)."""
    n = len(x_nodos)
    bases = []
    total = 0.0
    for i in range(n):
        li = 1.0
        for j in range(n):
            if i != j:
                li *= (t - x_nodos[j]) / (x_nodos[i] - x_nodos[j])
        bases.append(li)
        total += y_nodos[i] * li
    return total, bases


def formatear_fecha_hora(t_dias: float) -> str:
    inicio = datetime(2023, 6, 22, 0, 0)
    instante = inicio + timedelta(days=t_dias)
    return instante.strftime("%d de junio de 2023, %H:%M h")


def main() -> None:
    raiz = Path(__file__).resolve().parent.parent
    datos = cargar_caudal(raiz / "data" / "caudal_maule.csv")
    carpeta_res = raiz / "results"
    carpeta_res.mkdir(parents=True, exist_ok=True)

    # P2.1: Vandermonde 4x4 para S = {0, 1, 2, 3}
    nodos_3 = [0.0, 1.0, 2.0, 3.0]
    y_3 = [datos[int(t)] for t in nodos_3]
    V = [[t**3, t**2, t, 1.0] for t in nodos_3]
    coef_3 = resolver_gauss_pivoteo(V, y_3)  # [a3, a2, a1, a0]
    a3, a2, a1, a0 = coef_3

    # Verificación externa con NumPy
    coef_np = np.linalg.solve(np.array(V), np.array(y_3))

    print("=== P2.1: SISTEMA DE VANDERMONDE 4x4 ===")
    for fila, rhs in zip(V, y_3):
        print(f"  [{fila[0]:5.1f}  {fila[1]:5.1f}  {fila[2]:5.1f}  {fila[3]:5.1f}] | {rhs:10.4f}")
    print(f"Coeficientes: a3 = {a3:.4f}, a2 = {a2:.4f}, a1 = {a1:.4f}, a0 = {a0:.4f}")
    print(f"Diferencia máxima vs NumPy: {np.max(np.abs(np.array(coef_3) - coef_np)):.4e}")

    # P2.2: Verificación en t = 2.5 con Vandermonde y Lagrange
    t_eval = 2.5
    val_vand = a3 * (t_eval**3) + a2 * (t_eval**2) + a1 * t_eval + a0
    val_lag, bases_lag = evaluar_lagrange(nodos_3, y_3, t_eval)

    print("\n=== P2.2: VERIFICACIÓN EN t = 2.5 días ===")
    print(f"Bases L_i(2.5): {[round(b, 4) for b in bases_lag]}")
    print(f"P3(2.5) Vandermonde: {val_vand:.4f} m^3/s")
    print(f"P3(2.5) Lagrange   : {val_lag:.4f} m^3/s")

    # P2.3: Derivada P3'(t) = 3*a3*t^2 + 2*a2*t + a1 = 0
    A_q = 3.0 * a3
    B_q = 2.0 * a2
    C_q = a1
    disc = B_q**2 - 4.0 * A_q * C_q
    r1 = (-B_q + math.sqrt(disc)) / (2.0 * A_q)
    r2 = (-B_q - math.sqrt(disc)) / (2.0 * A_q)
    t_peak3 = r1 if 0.0 <= r1 <= 3.0 else r2
    q_peak3 = a3 * (t_peak3**3) + a2 * (t_peak3**2) + a1 * t_peak3 + a0
    fecha_peak3 = formatear_fecha_hora(t_peak3)

    print("\n=== P2.3: PEAK CÚBICO P3'(t) = 0 ===")
    print(f"Raíces de P3'(t) = 0: t1 = {r1:.4f} días, t2 = {r2:.4f} días")
    print(f"Raíz física elegida : t* = {t_peak3:.4f} días ({fecha_peak3})")
    print(f"Caudal máximo P3(t*): {q_peak3:.4f} m^3/s")

    # P2.4: Polinomio cuadrático en S = {1, 2, 3}
    nodos_2 = [1.0, 2.0, 3.0]
    y_2 = [datos[int(t)] for t in nodos_2]
    V2 = [[t**2, t, 1.0] for t in nodos_2]
    b2, b1, b0 = resolver_gauss_pivoteo(V2, y_2)
    t_peak2 = -b1 / (2.0 * b2)
    q_peak2 = b2 * (t_peak2**2) + b1 * t_peak2 + b0
    fecha_peak2 = formatear_fecha_hora(t_peak2)

    print("\n=== P2.4: COMPARACIÓN CON PEAK CUADRÁTICO S = {1, 2, 3} ===")
    print(f"P2(t) = {b2:.4f}*t^2 + {b1:.4f}*t + {b0:.4f}")
    print(f"Peak cuadrático: t* = {t_peak2:.4f} días ({fecha_peak2}), Q_max = {q_peak2:.4f} m^3/s")
    print(f"Diferencia caudal peak (P3 - P2): {q_peak3 - q_peak2:.4f} m^3/s")

    with (carpeta_res / "p2_resultados.txt").open(mode="w", encoding="utf-8") as f:
        f.write("PREGUNTA 2 - VANDERMONDE Y LAGRANGE\n")
        f.write(f"P3(t) = {a3:.4f} t^3 + {a2:.4f} t^2 + {a1:.4f} t + {a0:.4f}\n")
        f.write(f"P3(2.5) Vandermonde = {val_vand:.4f} m^3/s | Lagrange = {val_lag:.4f} m^3/s\n")
        f.write(f"Raíces P3'(t)=0: {r1:.4f} y {r2:.4f} días\n")
        f.write(f"Peak P3: t* = {t_peak3:.4f} días ({fecha_peak3}) -> Q_max = {q_peak3:.4f} m^3/s\n")
        f.write(f"Peak P2: t* = {t_peak2:.4f} días ({fecha_peak2}) -> Q_max = {q_peak2:.4f} m^3/s\n")

    t_grid = np.linspace(0.0, 3.0, 200)
    q3_grid = a3 * (t_grid**3) + a2 * (t_grid**2) + a1 * t_grid + a0
    t_grid2 = np.linspace(1.0, 3.0, 150)
    q2_grid = b2 * (t_grid2**2) + b1 * t_grid2 + b0

    plt.figure(figsize=(8, 4.5))
    plt.plot(t_grid, q3_grid, label="Polinomio cúbico P3(t)", color="navy")
    plt.plot(t_grid2, q2_grid, "--", label="Polinomio cuadrático P2(t)", color="darkgreen")
    plt.scatter(nodos_3, y_3, color="black", zorder=5, label="Nodos Tabla 2")
    plt.scatter([t_peak3], [q_peak3], color="crimson", s=70, zorder=6, label=f"Peak P3: {q_peak3:.2f} m3/s (t={t_peak3:.4f})")
    plt.scatter([t_peak2], [q_peak2], color="darkorange", marker="s", s=65, zorder=6, label=f"Peak P2: {q_peak2:.2f} m3/s (t={t_peak2:.4f})")
    plt.title("Estimación del peak de crecida del río Maule")
    plt.xlabel("Tiempo t [días desde 22-jun 00:00]")
    plt.ylabel("Caudal Q(t) [m^3/s]")
    plt.grid(True, linestyle="--", alpha=0.5)
    plt.legend()
    plt.tight_layout()
    plt.savefig(carpeta_res / "p2_peak_crecida.png", dpi=150)
    plt.close()


if __name__ == "__main__":
    main()