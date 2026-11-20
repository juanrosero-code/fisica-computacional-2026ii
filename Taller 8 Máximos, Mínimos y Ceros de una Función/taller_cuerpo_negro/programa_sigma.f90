program programa_sigma
  use modulo_romberg
  implicit none

  real(dp), parameter :: tol = 1.0e-8_dp
  integer, parameter  :: kmax = 20

  !Constantes físicas fundamentales para el cálculo de sigma
  real(dp), parameter :: h  = 6.62607015e-34_dp   ! J s
  real(dp), parameter :: c  = 299792458.0_dp      ! m / s
  real(dp), parameter :: kb = 1.380649e-23_dp     ! J / K
  real(dp), parameter :: factor_sigma = 2.0_dp * pi * kb**4 / (h**3 * c**2)

  real(dp), allocatable :: S_cv(:, :), S_sin(:, :)
  real(dp) :: integral_cv, integral_sin, sigma_cv, sigma_sin, pi4_15
  integer  :: k_final_cv, n_eval_cv, k_final_sin, n_eval_sin
  integer  :: ur

  !Constante pi^4 / 15 de referencia teórica
  pi4_15 = pi**4 / 15.0_dp

  !Integración con cambio de variable en [0, 1]
  call romberg(0.0_dp, 1.0_dp, tol, kmax, 3, S_cv, k_final_cv, n_eval_cv)
  integral_cv = S_cv(k_final_cv, k_final_cv)
  sigma_cv = factor_sigma * integral_cv  ! Cálculo físico real de sigma

  !Integración sin cambio de variable en [0, 100]
  call romberg(0.0_dp, 100.0_dp, tol, kmax, 4, S_sin, k_final_sin, n_eval_sin)
  integral_sin = S_sin(k_final_sin, k_final_sin)
  sigma_sin = factor_sigma * integral_sin  ! Cálculo físico real de sigma

  !Escritura del archivo resultado_sigma.dat
  open(newunit=ur, file='resultado_sigma.dat', status='replace', action='write')
  write(ur, '(I5, 2X, I10, 2X, ES24.16, 2X, ES24.16)') k_final_cv, n_eval_cv, integral_cv, sigma_cv
  write(ur, '(I5, 2X, I10, 2X, ES24.16, 2X, ES24.16)') k_final_sin, n_eval_sin, integral_sin, sigma_sin
  close(ur)

  print *, '--- Resultados ---'
  print '(a,es24.16)', 'Integral con cambio de variable:     ', integral_cv
  print '(a,i5)',      'Nivel k final (con cambio):          ', k_final_cv
  print '(a,es24.16)', 'Sigma con cambio de variable:        ', sigma_cv
  print '(a,es24.16)', 'Integral sin cambio de variable:     ', integral_sin
  print '(a,i5)',      'Nivel k final (sin cambio):          ', k_final_sin
  print '(a,es24.16)', 'Sigma sin cambio de variable:        ', sigma_sin
  print '(a,es24.16)', 'Valor teorico (pi^4 / 15):           ', pi4_15

  ! Liberación de memoria
  deallocate(S_cv, S_sin)

end program programa_sigma
