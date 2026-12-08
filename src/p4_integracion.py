import csv
from pathlib import Path
import matplotlib.pyplot as plt


def cargar_caudal(ruta_csv: Path) -> dict[int, float]:
    datos: dict[int, float] = {}
    with ruta_csv.open(mode="r", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            datos[int(fila["t_dias"])] = float(fila["Q_m3s"])
    return datos


def trapecio_compuesto(y: list[float], h: float) -> float:
    """Regla del trapecio en n tramos (n+1 nodos)."""
    total = 0.0
    for i in range(len(y) - 1):
        total += (h / 2.0) * (y[i] + y[i + 1])
    return total


def simpson_13_bloques(y: list[float], h: float) -> float:
    """Regla de Simpson 1/3 aplicada en bloques de 2 tramos."""
    total = 0.0
    for i in range(0, len(y) - 1, 2):
        total += (h / 3.0) * (y[i] + 4.0 * y[i + 1] + y[i + 2])
    return total


def simpson_38_bloques(y: list[float], h: float) -> float:
    """Regla de Simpson 3/8 aplicada en bloques de 3 tramos."""
    total = 0.0
    for i in range(0, len(y) - 1, 3):
        total += (3.0 * h / 8.0) * (y[i] + 3.0 * y[i + 1] + 3.0 * y[i + 2] + y[i + 3])
    return total


def newton_cotes_n4_bloques(y: list[float], h: float) -> float:
    """Fórmula cerrada de Newton-Cotes n=4 (Boole) en bloques de 4 tramos."""
    total = 0.0
    for i in range(0, len(y) - 1, 4):
        total += (2.0 * h / 45.0) * (
            7.0 * y[i] + 32.0 * y[i + 1] + 12.0 * y[i + 2] + 32.0 * y[i + 3] + 7.0 * y[i + 4]
        )
    return total


def main() -> None:
    raiz = Path(__file__).resolve().parent.parent
    caudal = cargar_caudal(raiz / "data" / "caudal_maule.csv")
    carpeta_res = raiz / "results"
    carpeta_res.mkdir(parents=True, exist_ok=True)

    # 13 nodos t = 0..12 con h = 1 día = 86,400 s
    y = [caudal[t] for t in range(13)]
    h_seg = 86400.0
    factor_mm3 = 1_000_000.0

    v_trap_mm3 = trapecio_compuesto(y, h_seg) / factor_mm3
    v_simp13_mm3 = simpson_13_bloques(y, h_seg) / factor_mm3
    v_simp38_mm3 = simpson_38_bloques(y, h_seg) / factor_mm3
    v_nc4_mm3 = newton_cotes_n4_bloques(y, h_seg) / factor_mm3

    # P4.5: Volumen base sin temporal (268.15 m^3/s por 12 días) vs Colbún (1,544 Mm^3)
    q_base = 268.15
    v_base_mm3 = (q_base * 12.0 * h_seg) / factor_mm3
    exceso_mm3 = v_simp13_mm3 - v_base_mm3
    cap_colbun_mm3 = 1544.0
    pct_colbun = (exceso_mm3 / cap_colbun_mm3) * 100.0

    print("=== P4: VOLUMEN EVACUADO POR EL RÍO MAULE (t = 0 a 12 días) ===")
    print(f"  P4.1 Trapecio (12 tramos)        : {v_trap_mm3:.4f} Mm^3")
    print(f"  P4.2 Simpson 1/3 (6 bloques)     : {v_simp13_mm3:.4f} Mm^3")
    print(f"  P4.3 Simpson 3/8 (4 bloques)     : {v_simp38_mm3:.4f} Mm^3")
    print(f"  P4.4 Newton-Cotes n=4 (3 bloques): {v_nc4_mm3:.4f} Mm^3")
    print("\n=== P4.5: EXCESO POR TEMPORAL VS EMBALSE COLBÚN ===")
    print(f"  Volumen base (268.15 m^3/s * 12 d): {v_base_mm3:.4f} Mm^3")
    print(f"  Exceso (Simpson 1/3 - Base)       : {exceso_mm3:.4f} Mm^3")
    print(f"  Porcentaje embalse Colbún (1544)  : {pct_colbun:.4f} %")

    with (carpeta_res / "p4_resultados.txt").open(mode="w", encoding="utf-8") as f:
        f.write("PREGUNTA 4 - INTEGRACIÓN NUMÉRICA DE NEWTON-COTES\n")
        f.write(f"Trapecio (12 tramos)        : {v_trap_mm3:.4f} Mm^3\n")
        f.write(f"Simpson 1/3 (6 bloques)     : {v_simp13_mm3:.4f} Mm^3\n")
        f.write(f"Simpson 3/8 (4 bloques)     : {v_simp38_mm3:.4f} Mm^3\n")
        f.write(f"Newton-Cotes n=4 (3 bloques): {v_nc4_mm3:.4f} Mm^3\n")
        f.write(f"Volumen base sin temporal   : {v_base_mm3:.4f} Mm^3\n")
        f.write(f"Exceso de volumen           : {exceso_mm3:.4f} Mm^3\n")
        f.write(f"Equivalencia embalse Colbún : {pct_colbun:.4f} %\n")

    metodos = ["Trapecio\n(12 tramos)", "Simpson 1/3\n(6 bloques)", "Simpson 3/8\n(4 bloques)", "Newton-Cotes\nn=4 (3 bloques)"]
    valores = [v_trap_mm3, v_simp13_mm3, v_simp38_mm3, v_nc4_mm3]
    plt.figure(figsize=(8, 4.2))
    barras = plt.bar(metodos, valores, color=["steelblue", "navy", "teal", "darkcyan"])
    plt.ylim(2600, 2690)
    for b in barras:
        plt.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.5, f"{b.get_height():.4f}", ha="center", fontsize=9)
    plt.title("Volumen evacuado por el Maule según regla de Newton-Cotes [Mm^3]")
    plt.ylabel("Volumen [Mm^3]")
    plt.grid(axis="y", linestyle="--", alpha=0.5)
    plt.tight_layout()
    plt.savefig(carpeta_res / "p4_volumenes_newton_cotes.png", dpi=150)
    plt.close()


if __name__ == "__main__":
    main()