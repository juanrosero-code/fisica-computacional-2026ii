
! ============================================================================
! Modulo: fourier
! Proposito: Generacion de la matriz DFT y calculo de la transformada discreta
!            de Fourier directa e inversa mediante multiplicacion matricial.
! Uso: Compilacion con F2PY hacia el modulo de extension "fou" en Python.
! ============================================================================

module fourier
  implicit none
contains

  ! Subrutina: matriz_dft
  ! Entradas:
  !   n - dimension de la matriz cuadrada (entero)
  ! Salidas:
  !   w(n, n) - matriz de Fourier compleja de doble precision con entradas
  !             w(j, k) = exp(-2*pi*i*(j-1)*(k-1)/n), indexada desde 1.
  subroutine matriz_dft(n, w)
    integer, intent(in) :: n
    complex(8), intent(out) :: w(n, n)
    integer :: j, k
    integer(8) :: residuo
    real(8) :: angulo
    real(8), parameter :: pi = 4.0d0*atan(1.0d0)

    if (n <= 0) return
    do k = 1, n
      do j = 1, n
        residuo = mod(int(j - 1, 8) * int(k - 1, 8), int(n, 8))
        angulo = -2.0d0*pi*real(residuo,8)/real(n,8)
        w(j,k) = cmplx(cos(angulo), sin(angulo), kind=8)
      end do
    end do
  end subroutine matriz_dft

  ! Subrutina: dft
  ! Entradas:
  !   n    - longitud del vector de entrada (entero)
  !   x(n) - vector de muestras complejas en el dominio original
  ! Salidas:
  !   xf(n) - espectro discreto resultante xf = W * x
  subroutine dft(n, x, xf)
    integer, intent(in) :: n
    complex(8), intent(in) :: x(n)
    complex(8), intent(out) :: xf(n)
    complex(8), allocatable :: w(:,:)

    if (n <= 0) return
    allocate(w(n,n))
    call matriz_dft(n, w)
    xf = matmul(w, x)
    deallocate(w)
  end subroutine dft

  ! Subrutina: idft
  ! Entradas:
  !   n     - longitud del espectro de entrada (entero)
  !   xf(n) - coeficientes espectrales complejos
  ! Salidas:
  !   x(n)  - senal recuperada x = (W^H * xf) / n
  subroutine idft(n, xf, x)
    integer, intent(in) :: n
    complex(8), intent(in) :: xf(n)
    complex(8), intent(out) :: x(n)
    complex(8), allocatable :: w(:,:)

    if (n <= 0) return
    allocate(w(n, n))
    call matriz_dft(n, w)
    x = matmul(conjg(transpose(w)), xf) / dble(n)
    deallocate(w)
  end subroutine idft

end module fourier
