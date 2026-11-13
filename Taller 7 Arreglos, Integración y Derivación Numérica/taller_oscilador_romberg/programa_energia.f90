
program programa_energia
  use modulo_romberg, only: dp, romberg, energia
  implicit none

  integer, parameter :: kmax = 14
  real(dp), parameter :: t_final = 3.0_dp, tol = 1.0e-6_dp
  real(dp), allocatable :: s(:,:)
  real(dp) :: e_dis, e_referencia, diferencia
  integer :: k_final, n_eval, k, j, unidad

  !Llamada al método de Romberg
  call romberg(0.0_dp, t_final, tol, kmax, 1, s, k_final, n_eval)
  e_dis = s(k_final, k_final)
  e_referencia = energia(0.0_dp) - energia(t_final)
  diferencia = abs(e_dis - e_referencia)

  !Guardar la tabla de Romberg en la carpeta requerida
  open(newunit=unidad, file='tabla_energia.dat', status='replace', action='write')
  do k = 0, k_final
     write(unidad, '(i3,1x,*(es23.15,1x))') k, (s(k, j), j = 0, k)
  end do
  close(unidad)

  !Guardar el resultado numérico
  open(newunit=unidad, file='resultado_energia.dat', status='replace', action='write')
  write(unidad, '(i0,1x,i0,1x,3(es24.16,1x))') k_final, n_eval, e_dis, e_referencia, diferencia
  close(unidad)

  !Mensajes informativos en consola (inspirados en el enfoque de tu compañero)
  print '(a,es20.12)', 'Energía disipada (J/kg): ', e_dis
  print '(a,es20.12)', 'E(0)-E(3) (J/kg):       ', e_referencia
  print '(a,es12.4)',  'Diferencia absoluta:   ', diferencia
  print '(a,i0,a,i0)', 'Romberg: nivel ', k_final, ', evaluaciones ', n_eval

  deallocate(s)
end program programa_energia
