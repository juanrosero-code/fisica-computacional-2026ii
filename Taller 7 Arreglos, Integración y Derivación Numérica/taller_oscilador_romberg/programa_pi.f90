
program programa_pi
  use modulo_romberg, only: dp, pi, romberg
  implicit none
  
  integer, parameter :: kmax = 15
  real(dp), parameter :: a = 0.0_dp, b = 1.0_dp, tol = 1.0e-5_dp
  real(dp), allocatable :: s(:,:)
  real(dp) :: pi_calculado, error_val
  integer :: k_final, n_eval, unidad

  !Llamando al método de Romberg usando la opción 2 
  call romberg(a, b, tol, kmax, 2, s, k_final, n_eval)
  pi_calculado = s(k_final, k_final)
  error_val = abs(pi_calculado - pi)

  !Guarda el resultado en resultado_pi.dat
  open(newunit=unidad, file='resultado_pi.dat', status='replace', action='write')
  write(unidad, '(i0,1x,i0,1x,es24.16,1x,es24.16)') k_final, n_eval, pi_calculado, error_val
  close(unidad)
  
  print '(a,es24.16)', 'Valor de pi obtenido:      ', pi_calculado
  print '(a,es24.16)', 'Valor real de pi (módulo): ', pi
  print '(a,es12.4)',  'Error absoluto:       ', error_val
  print '(a,i0,a,i0)', 'Romberg: nivel ', k_final, ', evaluaciones ', n_eval
  deallocate(s)
end program programa_pi
