
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline

# Constantes físicas
H = 6.62607015e-34
C = 299792458.0
KB = 1.380649e-23
T_SOL = 5772.0


def calcular_planck(lambda_nm):
    """Calcula la radiancia espectral B_lambda a partir de nanómetros."""
    lam_m = np.asarray(lambda_nm, dtype=np.float64) * 1e-9
    exponente = (H * C) / (lam_m * KB * T_SOL)
    return (2.0 * H * C**2) / (lam_m**5 * np.expm1(exponente))


def seleccionar_maximo_valido(spline_derivada, valor_referencia):
    """
    Obtiene las raíces de la derivada dentro del dominio (extrapolate=False),
    filtra aquellas con segunda derivada negativa (curvatura hacia abajo / máximo local)
    y selecciona la más cercana al máximo discreto para evitar ceros espurios.
    """
    raices = spline_derivada.roots(extrapolate=False)
    raices_validas = raices[np.isfinite(raices)]
    
    #Evaluar la segunda derivada del spline < 0
    spline_segunda = spline_derivada.derivative()
    raices_validas = raices_validas[spline_segunda(raices_validas) < 0]
    
    if raices_validas.size == 0:
        raise ValueError("No se encontró ningún máximo local válido en el rango analizado.")
    
    indice_cercano = np.argmin(np.abs(raices_validas - valor_referencia))
    return raices_validas[indice_cercano]


def resolver_malla(dl):
    """Construye la malla uniforme, evalúa B_lambda y calcula los máximos por (a), (b) y (c)."""
    lam = np.arange(100.0, 3000.0 + 1e-7, dl, dtype=np.float64)
    B = calcular_planck(lam)
    
    #Método (a): Valor máximo directo del arreglo
    idx_max = np.argmax(B)
    lam_a = lam[idx_max]
    
    #Normalización del arreglo
    y = B / np.max(B)
    
    #Método (b): Cero del spline de la derivada central usando rebanadas
    d_central = (y[2:] - y[:-2]) / (2.0 * dl)
    lam_interior = lam[1:-1]
    spline_derivada_central = CubicSpline(lam_interior, d_central)
    lam_b = seleccionar_maximo_valido(spline_derivada_central, lam_a)
    
    #Método (c): Cero de la derivada del spline global de B_lambda
    spline_global = CubicSpline(lam, y)
    spline_dB = spline_global.derivative()
    lam_c = seleccionar_maximo_valido(spline_dB, lam_a)
    
    return lam, B, np.array([lam_a, lam_b, lam_c])


def main():
    #Lectura de la constante de desplazamiento 'b' y x3 desde constante_wien.dat
    try:
        datos_wien = np.loadtxt("constante_wien.dat")
        if datos_wien.ndim == 0 or datos_wien.size == 1:
            b_wien = float(datos_wien)
            x3_val = 2.8214393721220787
        elif len(datos_wien) >= 3:
            x5_val, x3_val, b_wien = datos_wien[0], datos_wien[1], datos_wien[2]
        else:
            b_wien = datos_wien[-1]
            x3_val = 2.8214393721220787
    except Exception:
        b_wien = 2.8977719551851722e-03
        x3_val = 2.8214393721220787

    #Referencia teórica de Wien
    lambda_wien_ref = (b_wien / T_SOL) * 1e9

    #Longitud de onda correspondiente al máximo
    lambda_freq_max = (H * C / (KB * T_SOL * x3_val)) * 1e9

    pasos_malla = [100.0, 50.0, 25.0, 12.5]
    matriz_filas = []

    print("CÁLCULOS MÁXIMO ESPECTRO SOLAR")
    for dl in pasos_malla:
        lam, B, maximos = resolver_malla(dl)
        errores_absolutos = np.abs(maximos - lambda_wien_ref)
        matriz_filas.append([dl, errores_absolutos[0], errores_absolutos[1], errores_absolutos[2]])
        print(f"Δλ = {dl:5.1f} nm -> Errores absolutos (a, b, c) [nm]: {errores_absolutos}")

        # Generación de la figura para la malla de 25 nm
        if dl == 25.0:
            fig, ax = plt.subplots(figsize=(9, 5))
            ax.plot(lam, B / 1e13, "o-", markersize=3, linewidth=1.5, color="#1A365D",
                    label=r"Espectro de Planck ($\Delta\lambda = 25$ nm)")
            ax.axvline(lambda_wien_ref, color="#C53030", linestyle="--", linewidth=1.5,
                       label=f"$\lambda_{{max}}$ Wien teórico: {lambda_wien_ref:.2f} nm")
            ax.axvline(lambda_freq_max, color="#2F855A", linestyle=":", linewidth=1.5,
                       label=f"$\lambda$ Máx. frecuencia: {lambda_freq_max:.2f} nm")
            ax.scatter([maximos[2]], [calcular_planck(maximos[2]) / 1e13], color="#D69E2E",
                       s=55, zorder=5, label=f"Spline (c): {maximos[2]:.2f} nm")
            
            ax.set_xlabel(r"Longitud de onda $\lambda$ (nm)", fontsize=11)
            ax.set_ylabel(r"Radiancia $B_\lambda$ ($10^{13}$ W m$^{-3}$ sr$^{-1}$)", fontsize=11)
            ax.set_title(r"Espectro de Emisión Solar Idealizado ($T = 5772$ K)", fontsize=13, fontweight="bold")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=9, loc="upper right")
            fig.tight_layout()
            fig.savefig("espectro_solar.png", dpi=200)
            plt.close(fig)

    #Escritura del archivo de salida maximo_espectro.dat con formato requerido
    np.savetxt("maximo_espectro.dat", matriz_filas, fmt="%24.16e")
    print("\nArchivos generados exitosamente:")
    print(" - maximo_espectro.dat")
    print(" - espectro_solar.png")
    print(f"Valor de referencia λ_Wien: {lambda_wien_ref:.6f} nm")
    print(f"Máximo en frecuencia λ_nu:  {lambda_freq_max:.6f} nm")


if __name__ == "__main__":
    main()
