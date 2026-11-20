
module modulo_ceros
  implicit none

  integer, parameter :: dp = kind(1.0d0)

contains

  !Función F(x) = x - n * (1 - exp(-x))
  real(dp) function funcion_F(x, n) result(f)
    real(dp), intent(in) :: x, n
    f = x - n * (1.0_dp - exp(-x))
  end function funcion_F

  !Derivada analítica F'(x) = 1 - n * exp(-x)
  real(dp) function derivada_F(x, n) result(df)
    real(dp), intent(in) :: x, n
    df = 1.0_dp - n * exp(-x)
  end function derivada_F


  !Método de Bisección (Parada: b - c <= tol)
  subroutine biseccion(a, b, n, tol, max_iter, raiz, iteraciones, historial)
    real(dp), intent(in) :: a, b, n, tol
    integer, intent(in) :: max_iter
    real(dp), intent(out) :: raiz
    integer, intent(out) :: iteraciones
    real(dp), intent(out), optional :: historial(:)

    real(dp) :: al, bl, c, fa, fc
    integer :: k

    al = a
    bl = b
    fa = funcion_F(al, n)

    if (fa * funcion_F(bl, n) >= 0.0_dp) then
      error stop 'biseccion: F(a) y F(b) deben tener signos opuestos'
    end if

    iteraciones = 0
    do k = 1, max_iter
      c = 0.5_dp * (al + bl)
      iteraciones = k

      if (present(historial)) then
        if (k <= size(historial)) historial(k) = c
      end if

      ! Criterio de parada exacto de la tabla: b - c <= tol
      if ((bl - c) <= tol) then
        exit
      end if

      fc = funcion_F(c, n)
      if (fa * fc <= 0.0_dp) then
        bl = c
      else
        al = c
        fa = fc
      end if
    end do

    raiz = c
  end subroutine biseccion


  !Método de Newton-Raphson (Parada: |x_{k+1} - x_k| < tol)
  subroutine newton(x0, n, tol, max_iter, raiz, iteraciones, historial)
    real(dp), intent(in) :: x0, n, tol
    integer, intent(in) :: max_iter
    real(dp), intent(out) :: raiz
    integer, intent(out) :: iteraciones
    real(dp), intent(out), optional :: historial(:)
    real(dp) :: x_actual, x_nuevo, dfx
    integer :: k

    x_actual = x0
    iteraciones = 0
    do k = 1, max_iter
      dfx = derivada_F(x_actual, n)
      if (abs(dfx) < tiny(1.0_dp)) then
        error stop 'newton: derivada nula o cercana a cero'
      end if

      x_nuevo = x_actual - funcion_F(x_actual, n) / dfx
      iteraciones = k

      if (present(historial)) then
        if (k <= size(historial)) historial(k) = x_nuevo
      end if

      ! Criterio de parada exacto: |x_{k+1} - x_k| < tol
      if (abs(x_nuevo - x_actual) < tol) then
        x_actual = x_nuevo
        exit
      end if
      
      x_actual = x_nuevo
    end do
    raiz = x_actual
  end subroutine newton

  !Método de la Secante (Parada: |x_{k+1} - x_k| < tol)
  subroutine secante(x0, x1, n, tol, max_iter, raiz, iteraciones, historial)
    real(dp), intent(in) :: x0, x1, n, tol
    integer, intent(in) :: max_iter
    real(dp), intent(out) :: raiz
    integer, intent(out) :: iteraciones
    real(dp), intent(out), optional :: historial(:)

    real(dp) :: xa, xb, x_nuevo, fa, fb
    integer :: k

    xa = x0
    xb = x1
    fa = funcion_F(xa, n)
    fb = funcion_F(xb, n)
    iteraciones = 0
    do k = 1, max_iter
      if (abs(fb - fa) < tiny(1.0_dp)) then
        error stop 'secante: division por cero en el denominador'
      end if

      x_nuevo = xb - fb * (xb - xa) / (fb - fa)
      iteraciones = k

      if (present(historial)) then
        if (k <= size(historial)) historial(k) = x_nuevo
      end if

      !Criterio de parada exacto: |x_{k+1} - x_k| < tol
      if (abs(x_nuevo - xb) < tol) then
        xb = x_nuevo
        exit
      end if

      xa = xb
      fa = fb
      xb = x_nuevo
      fb = funcion_F(xb, n)
    end do
    raiz = xb
  end subroutine secante
end module modulo_ceros
