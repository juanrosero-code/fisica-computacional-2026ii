! ============================================================
! Módulo: edo              Biblioteca F2PY: edof
! Problema: velocidad en caida con arrastre cuadratico del aire
!           dv/dt = g * (1 - (v/vt)**2)
!
! Todas las velocidades se expresan en m/s y los tiempos en s.
! El nucleo usa exclusivamente Euler, RK2 y RK4 implementados aqui:
! no se utiliza la solucion analitica para avanzar la solucion.
! Se evitan STOP e impresiones porque la biblioteca la llama Python.
! ==============================================================
module edo
  implicit none
  real(8), parameter :: g = 9.81d0
  real(8), parameter :: vt = 50.0d0

contains
  ! -------------------------------------------------------------
  ! f: aceleracion en el instante t y velocidad v.
  ! Para este modelo la aceleracion no depende explicitamente de t.
  ! -------------------------------------------------------------

  function f(t, v) result(dvdt)
    real(8), intent(in) :: t, v
    real(8) :: dvdt
    dvdt = g * (1.0d0 - (v / vt)**2)
  end function f

  ! -------------------------------------------------------------
  ! paso: calcula una unica actualizacion desde (t,v) hasta t+h.
  ! metodo=1: Euler (una evaluacion)
  ! metodo=2: RK2 de punto medio (dos evaluaciones)
  ! metodo=3: RK4 clasico (cuatro evaluaciones)
  ! Cada etapa se evalua con el tiempo y la velocidad que le toca.
  ! -------------------------------------------------------------

  function paso(metodo, t, v, h) result(v_sig)
    integer, intent(in) :: metodo
    real(8), intent(in) :: t, v, h
    real(8) :: v_sig, k1, k2, k3, k4

    select case (metodo)
    case (1) ! Euler: pendiente del extremo izquierdo
       v_sig = v + h * f(t, v)

    case (2) ! RK2: estimar el punto medio con medio paso de Euler
       k1 = f(t, v)
       k2 = f(t + 0.5d0*h, v + 0.5d0*h*k1)
       v_sig = v + h * k2

    case (3) ! RK4: pendientes de inicio, dos puntos medios y final
       k1 = f(t, v)
       k2 = f(t + 0.5d0*h, v + 0.5d0*h*k1)
       k3 = f(t + 0.5d0*h, v + 0.5d0*h*k2)
       k4 = f(t + h, v + h*k3)
       v_sig = v + (h / 6.0d0) * (k1 + 2.0d0*k2 + 2.0d0*k3 + k4)
    case default ! Ante un identificador invalido, no abortar el interprete
       v_sig = v
    end select
  end function paso

  ! -------------------------------------------------------------
  ! resolver: genera n+1 muestras a partir de v(0)=v0.
  ! Devuelve t y v, comenzando en el indice 1 de Fortran.
  ! Se avanza primero v usando t(i) y luego se actualiza t(i+1).
  ! -------------------------------------------------------------
  subroutine resolver(metodo, h, n, v0, t, v)
    integer, intent(in) :: metodo, n
    real(8), intent(in) :: h, v0
    real(8), intent(out) :: t(n+1), v(n+1)
    integer :: i

    t(1) = 0.0d0
    v(1) = v0
    do i = 1, n
       v(i+1) = paso(metodo, t(i), v(i), h)
       t(i+1) = t(i) + h
    end do
  end subroutine resolver

end module edo
