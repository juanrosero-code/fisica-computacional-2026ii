import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GAMMA = 0.5
OMEGA = 2.0 * np.pi
T_FINAL = 3.0

def posicion(t):
    """x(t) = exp(-gamma*t)*cos(omega*t)"""
    return np.exp(-GAMMA * t) * np.cos(OMEGA * t)

def velocidad_exacta(t):
    """Derivada analítica de x(t)"""
    return -np.exp(-GAMMA * t) * (GAMMA * np.cos(OMEGA * t) + OMEGA * np.sin(OMEGA * t))

def aceleracion_exacta(t):
    """Segunda derivada analítica"""
    return np.exp(-GAMMA * t) * ((GAMMA**2 - OMEGA**2) * np.cos(OMEGA * t) + 2.0 * GAMMA * OMEGA * np.sin(OMEGA * t))

def calcular(dt):
    """Genera malla, derivadas numéricas y errores máximos para un paso"""
    n = int(round(T_FINAL / dt))
    t = np.linspace(0.0, T_FINAL, n + 1, dtype=np.float64)
    x = posicion(t)

    # Rebanadas de Numpy sin ciclos
    v_adelantada = (x[1:] - x[:-1]) / dt
    v_atrasada = (x[1:] - x[:-1]) / dt
    v_central = (x[2:] - x[:-2]) / (2.0 * dt)
    v_cinco = (x[:-4] - 8.0 * x[1:-3] + 8.0 * x[3:-1] - x[4:]) / (12.0 * dt)

    # Segunda derivada central para la aceleración
    a_central = (x[2:] - 2.0 * x[1:-1] + x[:-2]) / (dt * dt)  # tiempos t[1:-1]

    errores = np.array([
        np.max(np.abs(v_adelantada - velocidad_exacta(t[:-1]))),
        np.max(np.abs(v_atrasada - velocidad_exacta(t[1:]))),
        np.max(np.abs(v_central - velocidad_exacta(t[1:-1]))),
        np.max(np.abs(v_cinco - velocidad_exacta(t[2:-2]))),
        np.max(np.abs(a_central - aceleracion_exacta(t[1:-1]))),
    ], dtype=np.float64)
    return t, x, v_central, a_central, errores

def main():
    # Se ejecutan ambos pasos requeridos llamando correctamente a 'calcular'
    t_01, x_01, v_01, a_01, err_01 = calcular(0.01)
    _, _, _, _, err_005 = calcular(0.005)
    
    # Exportar los datos con dt = 0.01
    np.savetxt(
        'derivadas_oscilador.dat',
        np.column_stack((t_01[1:-1], x_01[1:-1], v_01, a_01)),
        fmt='%.16e'
    )
    
    # Exportar la tabla de errores máximos
    matriz_errores = np.vstack((
        np.r_[0.01, err_01],
        np.r_[0.005, err_005]
    ))
    np.savetxt('errores_derivadas.dat', matriz_errores, fmt='%.16e')

    # Generación y guardado de la figura
    fig, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True)    
    tiempo_int = t_01[1:-1]  

    # Gráfica de la velocidad
    axes[0].plot(t_01, velocidad_exacta(t_01), label='Exacta', color='black', lw=1.8)
    axes[0].plot(tiempo_int, v_01, '--', label='Central (Numérica)', color='#162A54', lw=1.4)
    axes[0].set_ylabel('Velocidad [m/s]')
    axes[0].legend(frameon=True)
    axes[0].grid(True, alpha=0.3)

    # Gráfica de aceleración
    axes[1].plot(t_01, aceleracion_exacta(t_01), label='Exacta', color='black', lw=1.8)
    axes[1].plot(tiempo_int, a_01, '--', label='Central (Numérica)', color='#B02A20', lw=1.4)
    axes[1].set_xlabel('Tiempo $t$ [s]')
    axes[1].set_ylabel('Aceleración [m/s$^2$]')
    axes[1].legend(frameon=True)
    axes[1].grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig('derivadas_oscilador.png', dpi=200)
    plt.close(fig)

    # Mensajitos para mostrar
    print("--- RESULTADOS PARTE C ---")
    print(f"Error máx. velocidad central (dt=0.01): {err_01[2]:.5e}")
    print(f"Error máx. aceleración central (dt=0.01): {err_01[4]:.5e}")
    print("Archivos generados exitosamente: derivadas_oscilador.dat, errores_derivadas.dat, derivadas_oscilador.png")

if __name__ == '__main__':
    main()
