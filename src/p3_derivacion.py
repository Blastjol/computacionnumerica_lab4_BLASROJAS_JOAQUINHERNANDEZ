import csv
from pathlib import Path
import matplotlib.pyplot as plt


def cargar_lluvia(ruta_csv: Path) -> dict[int, float]:
    datos: dict[int, float] = {}
    with ruta_csv.open(mode="r", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            val = fila["P_mm"].strip()
            if val != "":
                datos[int(fila["t_h"])] = float(val)
    return datos


def cargar_caudal(ruta_csv: Path) -> dict[int, float]:
    datos: dict[int, float] = {}
    with ruta_csv.open(mode="r", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            datos[int(fila["t_dias"])] = float(fila["Q_m3s"])
    return datos


def derivada_central_3pts(f_menos: float, f_mas: float, h: float) -> float:
    """Fórmula de diferencias finitas centradas de 3 puntos: f'(x) ≈ (f(x+h) - f(x-h)) / (2h)."""
    return (f_mas - f_menos) / (2.0 * h)


def main() -> None:
    raiz = Path(__file__).resolve().parent.parent
    lluvia = cargar_lluvia(raiz / "data" / "lluvia_talca.csv")
    caudal = cargar_caudal(raiz / "data" / "caudal_maule.csv")
    carpeta_res = raiz / "results"
    carpeta_res.mkdir(parents=True, exist_ok=True)

    # P3.1: P'(t) con fórmula central h = 3 h
    tiempos_p = [6, 18, 30, 54, 78]
    h_p = 3.0
    derivadas_p: dict[int, float] = {}

    print("=== P3.1: INTENSIDAD DE LLUVIA P'(t) CON h = 3 h ===")
    for t in tiempos_p:
        dp = derivada_central_3pts(lluvia[t - 3], lluvia[t + 3], h_p)
        derivadas_p[t] = dp
        print(f"  t = {t:2d} h -> P'({t}) = ({lluvia[t+3]:.1f} - {lluvia[t-3]:.1f}) / 6 = {dp:.4f} mm/h")

    t_max_p = max(derivadas_p, key=lambda k: derivadas_p[k])
    i_max = derivadas_p[t_max_p]
    print(f"Mayor intensidad: {i_max:.4f} mm/h en t = {t_max_p} h")

    # P3.2: P'(78) con h = 1 h usando P(77) = 141.5 mm y P(79) = 148.7 mm
    p77, p79 = 141.5, 148.7
    dp78_h1 = derivada_central_3pts(p77, p79, 1.0)
    print("\n=== P3.2: COMPARACIÓN EN t = 78 h (h = 1 h vs h = 3 h) ===")
    print(f"  P'(78) con h = 1 h: ({p79:.1f} - {p77:.1f}) / 2 = {dp78_h1:.4f} mm/h")
    print(f"  P'(78) con h = 3 h: {derivadas_p[78]:.4f} mm/h (diferencia: {derivadas_p[78] - dp78_h1:.4f} mm/h)")

    # P3.3: Conversión de mayor intensidad (4.5000 mm/h) a m^3/h sobre 232 km^2
    area_m2 = 232.0 * 1_000_000.0  # 232 km^2 = 2.32e8 m^2
    caudal_lluvia_m3h = (i_max * 0.001) * area_m2
    print("\n=== P3.3: VOLUMEN HORARIO LLOVIDO SOBRE TALCA EN EL MÁXIMO ===")
    print(f"  {i_max:.4f} mm/h * 0.001 m/mm * {area_m2:.0f} m^2 = {caudal_lluvia_m3h:.4f} m^3/h")

    # P3.4: Q'(t) del río Maule con h = 1 día para t = 1..7
    tiempos_q = [1, 2, 3, 4, 5, 6, 7]
    h_q = 1.0
    derivadas_q: dict[int, float] = {}

    print("\n=== P3.4: TASA DE VARIACIÓN DEL CAUDAL Q'(t) CON h = 1 día ===")
    for t in tiempos_q:
        dq = derivada_central_3pts(caudal[t - 1], caudal[t + 1], h_q)
        derivadas_q[t] = dq
        print(f"  t = {t} días -> Q'({t}) = ({caudal[t+1]:.2f} - {caudal[t-1]:.2f}) / 2 = {dq:.4f} (m^3/s)/día")

    dia_sube_mas = max(derivadas_q, key=lambda k: derivadas_q[k])
    dia_baja_mas = min(derivadas_q, key=lambda k: derivadas_q[k])
    print(f"Subida más rápida: t = {dia_sube_mas} día (Q' = {derivadas_q[dia_sube_mas]:.4f} (m^3/s)/día)")
    print(f"Bajada más rápida: t = {dia_baja_mas} días (Q' = {derivadas_q[dia_baja_mas]:.4f} (m^3/s)/día)")

    with (carpeta_res / "p3_resultados.txt").open(mode="w", encoding="utf-8") as f:
        f.write("PREGUNTA 3 - DIFERENCIACIÓN NUMÉRICA (3 PUNTOS CENTRAL)\n")
        for t in tiempos_p:
            f.write(f"P'({t}) [h=3] = {derivadas_p[t]:.4f} mm/h\n")
        f.write(f"P'(78) [h=1] = {dp78_h1:.4f} mm/h\n")
        f.write(f"Mayor intensidad sobre Talca: {caudal_lluvia_m3h:.4f} m^3/h\n")
        for t in tiempos_q:
            f.write(f"Q'({t}) [h=1] = {derivadas_q[t]:.4f} (m^3/s)/día\n")

    plt.figure(figsize=(8, 4.2))
    plt.axhline(0, color="gray", linestyle="--", linewidth=1)
    plt.plot(tiempos_q, [derivadas_q[t] for t in tiempos_q], marker="o", color="teal", label="Q'(t) [(m^3/s)/día]")
    plt.title("Tasa de variación diaria del caudal del río Maule Q'(t)")
    plt.xlabel("Tiempo t [días desde 22-jun]")
    plt.ylabel("Q'(t) [(m^3/s)/día]")
    plt.grid(True, linestyle="--", alpha=0.5)
    plt.legend()
    plt.tight_layout()
    plt.savefig(carpeta_res / "p3_tasa_caudal.png", dpi=150)
    plt.close()


if __name__ == "__main__":
    main()