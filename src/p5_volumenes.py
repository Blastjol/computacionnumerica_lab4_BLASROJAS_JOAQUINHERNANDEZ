import csv
from pathlib import Path


def cargar_lluvia(ruta_csv: Path) -> dict[int, float]:
    datos: dict[int, float] = {}
    with ruta_csv.open(mode="r", encoding="utf-8") as f:
        for fila in csv.DictReader(f):
            val = fila["P_mm"].strip()
            if val != "":
                datos[int(fila["t_h"])] = float(val)
    return datos


def main() -> None:
    raiz = Path(__file__).resolve().parent.parent
    lluvia = cargar_lluvia(raiz / "data" / "lluvia_talca.csv")
    carpeta_res = raiz / "results"
    carpeta_res.mkdir(parents=True, exist_ok=True)

    # P5.1: Volumen total caído sobre Talca (P(96) = 155.8 mm, 232 km^2)
    p96 = lluvia[96]
    area_talca_m2 = 232.0 * 1_000_000.0
    vol_total_m3 = (p96 * 0.001) * area_talca_m2
    piscinas_olimpicas = vol_total_m3 / 2500.0

    print("=== P5.1: VOLUMEN TOTAL LLOVIDO SOBRE TALCA (4 DÍAS) ===")
    print(f"  Lluvia acumulada P(96) : {p96:.4f} mm")
    print(f"  Volumen total          : {vol_total_m3:.4f} m^3 ({vol_total_m3 / 1e6:.4f} Mm^3)")
    print(f"  Piscinas olímpicas     : {piscinas_olimpicas:.4f} piscinas (de 2,500 m^3)")

    # P5.2: Lluvia diaria el 23 de junio [24, 48] y el 24 de junio [48, 72]
    p24 = lluvia[24]
    p72 = lluvia[72]
    p48_est = 82.9100
    p48_real = 82.4000

    lluvia_23_est = p48_est - p24
    lluvia_24_est = p72 - p48_est

    lluvia_23_real = p48_real - p24
    lluvia_24_real = p72 - p48_real

    cambio_23 = lluvia_23_real - lluvia_23_est
    cambio_24 = lluvia_24_real - lluvia_24_est

    print("\n=== P5.2: LLUVIA DIARIA 23 Y 24 DE JUNIO (P(48) ESTIMADO VS REAL) ===")
    print(f"  Con P(48) estimado ({p48_est:.4f} mm):")
    print(f"    23 de junio = P(48) - P(24) = {lluvia_23_est:.4f} mm")
    print(f"    24 de junio = P(72) - P(48) = {lluvia_24_est:.4f} mm")
    print(f"  Con P(48) real ({p48_real:.4f} mm):")
    print(f"    23 de junio = P(48) - P(24) = {lluvia_23_real:.4f} mm (cambio: {cambio_23:+.4f} mm)")
    print(f"    24 de junio = P(72) - P(48) = {lluvia_24_real:.4f} mm (cambio: {cambio_24:+.4f} mm)")

    with (carpeta_res / "p5_resultados.txt").open(mode="w", encoding="utf-8") as f:
        f.write("PREGUNTA 5 - VOLÚMENES LLOVIDOS SOBRE TALCA\n")
        f.write(f"Volumen total llovido (96 h): {vol_total_m3:.4f} m^3\n")
        f.write(f"Equivalencia en piscinas    : {piscinas_olimpicas:.4f} piscinas\n")
        f.write(f"23 jun (estimado / real)    : {lluvia_23_est:.4f} mm / {lluvia_23_real:.4f} mm ({cambio_23:+.4f} mm)\n")
        f.write(f"24 jun (estimado / real)    : {lluvia_24_est:.4f} mm / {lluvia_24_real:.4f} mm ({cambio_24:+.4f} mm)\n")


if __name__ == "__main__":
    main()