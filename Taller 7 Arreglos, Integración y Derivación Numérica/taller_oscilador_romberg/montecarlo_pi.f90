program montecarlo_pi
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  integer, parameter :: M = 20
  real(dp), parameter :: pi_exacto = 4.0_dp * atan(1.0_dp)
  integer(8) :: i, n_total, n_aciertos, n_necesario
  integer :: j, n_sem
  integer, allocatable :: semilla(:)
  real(dp) :: u, v, x, y, pi_est, pi_primera, suma, media
  real(dp) :: p, sigma, tol_objetivo

  call random_seed(size=n_sem)
  allocate(semilla(n_sem))

  n_total = 10_8**6
  suma = 0.0_dp

  do j = 1, M
    semilla = 1000*6 + j
    call random_seed(put=semilla)

    n_aciertos = 0_8
    do i = 1, n_total
      call random_number(u)
      call random_number(v)
      x = 2.0_dp*u - 1.0_dp
      y = 2.0_dp*v - 1.0_dp
      if (x*x + y*y < 1.0_dp) n_aciertos = n_aciertos + 1_8
    end do
    pi_est = 4.0_dp * real(n_aciertos, dp) / real(n_total, dp)

    if (j == 1) pi_primera = pi_est
    suma = suma + pi_est
  end do

  media = suma / real(M, dp)

  !Muestras necesarias para un error estadístico de 10^-5
  tol_objetivo = 1.0e-5_dp
  p = pi_exacto / 4.0_dp
  sigma = 4.0_dp * sqrt(p * (1.0_dp - p))
  n_necesario = nint((sigma / tol_objetivo)**2, kind=8)

  print '(a, i0)',       'N muestras por corrida:           ', n_total
  print '(a, f12.6, a, es12.4)', '1 corrida (j=1) -> pi = ', pi_primera, ' | error = ', abs(pi_primera - pi_exacto)
  print '(a, f12.6, a, es12.4)', 'Media 20 corr.  -> pi = ', media,      ' | error = ', abs(media - pi_exacto)
  print '(a, i0)',       'Muestras para error 10^-5:        ', n_necesario

  deallocate(semilla)
end program montecarlo_pi
