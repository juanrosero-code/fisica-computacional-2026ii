module modulo_romberg
  implicit none

  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: pi = 4.0_dp*atan(1.0_dp)
  !Parámetros del problema
  real(dp), parameter :: gamma_val = 0.5_dp
  real(dp), parameter :: omega_val = 2.0_dp * pi
  real(dp), parameter :: omega0_sq = omega_val**2 + gamma_val**2

contains

  !Posición analítica x(t)
  real(dp) function posicion(t) result(x)
    real(dp), intent(in) :: t 
    x = exp(-gamma_val*t)*cos(omega_val*t)
  end function posicion

  !Velocidad analítica v(t)
  real(dp) function velocidad(t) result(v)
    real(dp), intent(in) :: t
    v = -exp(-gamma_val*t) * (gamma_val*cos(omega_val*t) + omega_val*sin(omega_val*t))
  end function velocidad

  !Energía
  real(dp) function energia(t) result(e)
    real(dp), intent(in) :: t
    e = 0.5_dp * velocidad(t)**2 + 0.5_dp * omega0_sq * posicion(t)**2
  end function energia

  ! Integrando de Planck con protección contra desbordes y serie para x -> 0
  real(dp) function planck(x) result(f)
    real(dp), intent(in) :: x
    real(dp) :: q
    if (x <= 0.0_dp .or. x >= 700.0_dp) then
      f = 0.0_dp
    else if (x < 1.0e-4_dp) then
      f = x*x*(1.0_dp - x/2.0_dp + x*x/12.0_dp)
    else
      q = exp(-x)
      f = x**3*q/(1.0_dp-q)
    end if
  end function planck

  !Selector de Integrandos
  real(dp) function integrando(t, opcion) result(f)
    real(dp), intent(in) :: t
    integer, intent(in) :: opcion
    real(dp) :: x

      select case(opcion)
        case(1) ! Energía disipada
          f = 2.0_dp * gamma_val * velocidad(t)**2
        case(2) ! Valor de pi
          f = 4.0_dp / (1.0_dp + t**2)
        case(3) ! Con cambio de variable x = t/(1-t) para [0, 1)
          if (t <= 0.0_dp .or. t >= 1.0_dp) then
            f = 0.0_dp
          else
            x = t / (1.0_dp - t)
            f = planck(x) / (1.0_dp - t)**2
          end if
        case(4) ! Sin cambio de variable x en [0, 100]
          f = planck(t)
        case default
          error stop 'opcion inválida'
      end select
  end function integrando

  !Subrutina de Romberg
  subroutine romberg(a, b, tol, kmax, opcion, S, k_final, n_eval)
    
    real(dp), intent(in) :: a, b, tol
    integer, intent(in) :: kmax, opcion
    real(dp), allocatable, intent(out) :: S(:,:)
    integer, intent(out) :: k_final, n_eval

    integer :: k, j, i, num_nuevos
    real(dp) :: h, suma, x

    !Validación de los parámetros de entrada
    if (kmax < 1 .or. tol <= 0.0_dp .or. b <= a) then
      error stop 'parámetros inválidos'
    end if

    allocate(S(0:kmax, 0:kmax))
    S=0.0_dp

    !Un subintérvalo en el nivel 0
    h = b - a
    S(0,0) = (h / 2.0_dp) * (integrando(a, opcion) + integrando(b, opcion))
    n_eval = 2
    k_final = 0

    do k = 1, kmax
      h = h / 2.0_dp
      suma = 0.0_dp
      num_nuevos = 2**(k - 1)

      do i = 1, num_nuevos
        x = a + real(2 * i - 1, dp) * h
        suma = suma + integrando(x, opcion)
      end do

      n_eval = n_eval + num_nuevos
      S(k, 0) = S(k - 1, 0) / 2.0_dp + h * suma

      !Extrapolación de Richardson
      do j = 1, k
        S(k, j) = S(k, j - 1) + (S(k, j - 1) - S(k - 1, j - 1)) / (4.0_dp**j - 1.0_dp)
      end do

      k_final = k
      if (abs(S(k, k) - S(k - 1, k - 1)) < tol) exit
    end do
  end subroutine romberg
end module modulo_romberg
