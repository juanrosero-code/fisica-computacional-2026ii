program programa_wien
  use modulo_ceros
  implicit none
  real(dp), parameter :: tol = 1.0e-10_dp
  integer, parameter  :: max_iter = 1000

  !Constantes físicas fundamentales
  real(dp), parameter :: h_planck = 6.62607015e-34_dp
  real(dp), parameter :: c_luz    = 2.99792458e8_dp
  real(dp), parameter :: k_boltz  = 1.380649e-23_dp

  real(dp) :: raiz_bis5, raiz_new5, raiz_sec5
  real(dp) :: raiz_bis3, raiz_new3, raiz_sec3
  real(dp) :: raiz_new5_alt, b_wien
  integer  :: it_bis5, it_new5, it_sec5
  integer  :: it_bis3, it_new3, it_sec3
  integer  :: it_new5_alt, k
  real(dp) :: hist_bis(max_iter), hist_new(max_iter), hist_sec(max_iter)

  !Para n = 5
  call biseccion(1.0_dp, 10.0_dp, 5.0_dp, tol, max_iter, raiz_bis5, it_bis5, hist_bis)
  print '(a,i0,a,i0,a,es24.16,a,i0)', 'n=', 5, ', metodo=', 1, ', raiz=', raiz_bis5, ', iteraciones=', it_bis5

  call newton(10.0_dp, 5.0_dp, tol, max_iter, raiz_new5, it_new5, hist_new)
  print '(a,i0,a,i0,a,es24.16,a,i0)', 'n=', 5, ', metodo=', 2, ', raiz=', raiz_new5, ', iteraciones=', it_new5

  call secante(10.0_dp, 9.0_dp, 5.0_dp, tol, max_iter, raiz_sec5, it_sec5, hist_sec)
  print '(a,i0,a,i0,a,es24.16,a,i0)', 'n=', 5, ', metodo=', 3, ', raiz=', raiz_sec5, ', iteraciones=', it_sec5

  !Para n = 3
  call biseccion(1.0_dp, 10.0_dp, 3.0_dp, tol, max_iter, raiz_bis3, it_bis3)
  print '(a,i0,a,i0,a,es24.16,a,i0)', 'n=', 3, ', metodo=', 1, ', raiz=', raiz_bis3, ', iteraciones=', it_bis3

  call newton(10.0_dp, 3.0_dp, tol, max_iter, raiz_new3, it_new3)
  print '(a,i0,a,i0,a,es24.16,a,i0)', 'n=', 3, ', metodo=', 2, ', raiz=', raiz_new3, ', iteraciones=', it_new3

  call secante(10.0_dp, 9.0_dp, 3.0_dp, tol, max_iter, raiz_sec3, it_sec3)
  print '(a,i0,a,i0,a,es24.16,a,i0)', 'n=', 3, ', metodo=', 3, ', raiz=', raiz_sec3, ', iteraciones=', it_sec3

  !Repetir Newton para n = 5 con x0 = 0.5
  call newton(0.5_dp, 5.0_dp, tol, max_iter, raiz_new5_alt, it_new5_alt)

  !Constante de Wien b con x_5 de Newton
  b_wien = (h_planck * c_luz) / (k_boltz * raiz_new5)

  !Escribir resultado_wien.dat
  open(unit=10, file='resultado_wien.dat', status='replace', action='write')
  write(10, '(I2, 2X, I2, 2X, ES23.15, 2X, I5)') 5, 1, raiz_bis5,     it_bis5
  write(10, '(I2, 2X, I2, 2X, ES23.15, 2X, I5)') 5, 2, raiz_new5,     it_new5
  write(10, '(I2, 2X, I2, 2X, ES23.15, 2X, I5)') 5, 3, raiz_sec5,     it_sec5
  write(10, '(I2, 2X, I2, 2X, ES23.15, 2X, I5)') 3, 1, raiz_bis3,     it_bis3
  write(10, '(I2, 2X, I2, 2X, ES23.15, 2X, I5)') 3, 2, raiz_new3,     it_new3
  write(10, '(I2, 2X, I2, 2X, ES23.15, 2X, I5)') 3, 3, raiz_sec3,     it_sec3
  write(10, '(I2, 2X, I2, 2X, ES23.15, 2X, I5)') 5, 4, raiz_new5_alt, it_new5_alt
  close(10)

  !Escribir iteraciones_wien.dat (n = 5: método, iteración, x)
  open(unit=20, file='iteraciones_wien.dat', status='replace', action='write')
  do k = 1, it_bis5
    write(20, '(I2, 2X, I5, 2X, ES23.15)') 1, k, hist_bis(k)
  end do
  do k = 1, it_new5
    write(20, '(I2, 2X, I5, 2X, ES23.15)') 2, k, hist_new(k)
  end do
  do k = 1, it_sec5
    write(20, '(I2, 2X, I5, 2X, ES23.15)') 3, k, hist_sec(k)
  end do
  close(20)

  !Escribir constante_wien.dat (Una línea: x_5, x_3, b [m K])
  open(unit=30, file='constante_wien.dat', status='replace', action='write')
  write(30, '(3(ES23.15, 2X))') raiz_new5, raiz_new3, b_wien
  close(30)

  !Impresión de los resultados finales en pantalla
  print '(a,es24.16)', 'Newton desde 0.5: ', raiz_new5_alt
  print '(a,es24.16)', 'Constante de Wien (m K): ', b_wien

end program programa_wien
