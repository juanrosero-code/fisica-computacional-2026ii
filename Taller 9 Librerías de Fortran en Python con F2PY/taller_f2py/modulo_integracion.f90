! Módulo: Reglas compuestas del trapecio y de Simpson para
!         integración numérica en Fortran, compilada con F2PY.

module integracion
  implicit none
contains

  ! trapecio: regla compuesta del trapecio
  ! Entradas: n, número de puntos; y(n), muestras f(x_i); h, paso
  ! Salida:   s, aproximación de la integral
  subroutine trapecio(n, y, h, s)
    integer, intent(in)  :: n
    real(8), intent(in)  :: y(n), h
    real(8), intent(out) :: s

    s = h * (0.5d0 * (y(1) + y(n)) + sum(y(2:n-1)))
  end subroutine trapecio

  ! simpson: regla compuesta de Simpson (requiere n impar)
  ! Entradas: n, número de puntos; y(n), muestras f(x_i); h, paso
  ! Salida:   s, aproximación de la integral
  subroutine simpson(n, y, h, s)
    integer, intent(in)  :: n
    real(8), intent(in)  :: y(n), h
    real(8), intent(out) :: s

    ! Índices pares: 2, 4, ..., n-1
    ! Índices impares interiores: 3, 5, ..., n-2
    s = (h / 3.0d0) * (y(1) + y(n) + 4.0d0 * sum(y(2:n-1:2)) + 2.0d0 * sum(y(3:n-2:2)))
  end subroutine simpson

end module integracion
