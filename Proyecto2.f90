program pendulo_forzado
implicit none

integer :: i, j, n
real :: t, t0, x0, v0, h
real :: nu, f, tau, omega
real, allocatable, dimension(:,:) :: x, x_pert
real, allocatable, dimension(:,:) :: k, k_pert
real :: x1, x2, x3, dx1

open(100, file="input_data.inp")
read(100, *)
read(100, *) n, t0, x0, v0, h
read(100, *)
read(100, *) nu, f, tau
close(100)

omega = 2.0 * 3.14159265358979323846 * f

allocate(x(0:n, 1:3))
allocate(x_pert(0:n, 1:3))
allocate(k(1:4, 1:3))
allocate(k_pert(1:4, 1:3))

! Inicialización
t = t0
x(0,1) = x0           ! Condición inicial 1: 0.0
x(0,2) = v0
x(0,3) = 0.0

x_pert(0,1) = x0 + 0.0001  ! Condición inicial 2: 0.0001
x_pert(0,2) = v0
x_pert(0,3) = 0.0

open(200, file="x1_vs_t.dat")
open(300, file="espacio_fase.dat")
open(400, file="velocidad.dat")
open(500, file="delta_x1.dat")      
open(600, file="ambas_trayectorias.dat")

!Condiciones iniciales
write(200, 20) t, modulo(x(0,1), 6.28318530717958647692)
write(300, 20) modulo(x(0,1), 6.28318530717958647692), x(0,2)
write(400, 20) t, x(0,2)
write(500, 20) t, 0.0001  ! Diferencia inicial
write(600, 30) t, modulo(x(0,1), 6.28318530717958647692), &
               modulo(x_pert(0,1), 6.28318530717958647692)

do i = 1, n
    x1 = x(i-1,1)
    x2 = x(i-1,2)
    x3 = x(i-1,3)

    k(1,1) = x2
    k(1,2) = -nu * x2 - sin(x1) + tau * sin(x3)
    k(1,3) = omega

    x1 = x(i-1,1) + h * k(1,1) / 2.0
    x2 = x(i-1,2) + h * k(1,2) / 2.0
    x3 = x(i-1,3) + h * k(1,3) / 2.0

    k(2,1) = x2
    k(2,2) = -nu * x2 - sin(x1) + tau * sin(x3)
    k(2,3) = omega

    x1 = x(i-1,1) + h * k(2,1) / 2.0
    x2 = x(i-1,2) + h * k(2,2) / 2.0
    x3 = x(i-1,3) + h * k(2,3) / 2.0

    k(3,1) = x2
    k(3,2) = -nu * x2 - sin(x1) + tau * sin(x3)
    k(3,3) = omega

    x1 = x(i-1,1) + h * k(3,1)
    x2 = x(i-1,2) + h * k(3,2)
    x3 = x(i-1,3) + h * k(3,3)

    k(4,1) = x2
    k(4,2) = -nu * x2 - sin(x1) + tau * sin(x3)
    k(4,3) = omega

    do j = 1, 3
        x(i,j) = x(i-1,j) + h * (k(1,j) + 2.0*k(2,j) + 2.0*k(3,j) + k(4,j)) / 6.0
    end do

    x1 = x_pert(i-1,1)
    x2 = x_pert(i-1,2)
    x3 = x_pert(i-1,3)

    k_pert(1,1) = x2
    k_pert(1,2) = -nu * x2 - sin(x1) + tau * sin(x3)
    k_pert(1,3) = omega

    x1 = x_pert(i-1,1) + h * k_pert(1,1) / 2.0
    x2 = x_pert(i-1,2) + h * k_pert(1,2) / 2.0
    x3 = x_pert(i-1,3) + h * k_pert(1,3) / 2.0

    k_pert(2,1) = x2
    k_pert(2,2) = -nu * x2 - sin(x1) + tau * sin(x3)
    k_pert(2,3) = omega

    x1 = x_pert(i-1,1) + h * k_pert(2,1) / 2.0
    x2 = x_pert(i-1,2) + h * k_pert(2,2) / 2.0
    x3 = x_pert(i-1,3) + h * k_pert(2,3) / 2.0

    k_pert(3,1) = x2
    k_pert(3,2) = -nu * x2 - sin(x1) + tau * sin(x3)
    k_pert(3,3) = omega

    x1 = x_pert(i-1,1) + h * k_pert(3,1)
    x2 = x_pert(i-1,2) + h * k_pert(3,2)
    x3 = x_pert(i-1,3) + h * k_pert(3,3)

    k_pert(4,1) = x2
    k_pert(4,2) = -nu * x2 - sin(x1) + tau * sin(x3)
    k_pert(4,3) = omega

    do j = 1, 3
        x_pert(i,j) = x_pert(i-1,j) + h * (k_pert(1,j) + 2.0*k_pert(2,j) + &
                       2.0*k_pert(3,j) + k_pert(4,j)) / 6.0
    end do

    t = t + h

    dx1 = abs(x(i,1) - x_pert(i,1))
    
    write(200, 20) t, modulo(x(i,1), 6.28318530717958647692)
    write(300, 20) modulo(x(i,1), 6.28318530717958647692), x(i,2)
    write(400, 20) t, x(i,2)
    write(500, 20) t, dx1  ! ∆x₁ vs tiempo
    write(600, 30) t, modulo(x(i,1), 6.28318530717958647692), &
                   modulo(x_pert(i,1), 6.28318530717958647692)

end do

close(200)
close(300)
close(400)
close(500)
close(600)

20 format(2F15.8)
30 format(3F15.8)

print *, "Simulación completada para:"
print *, "ν =", nu, "τ =", tau, "f =", f
print *, "Archivos generados: x1_vs_t.dat, espacio_fase.dat, velocidad.dat"
print *, "ARCHIVOS : delta_x1.dat, ambas_trayectorias.dat"
print *, "∆x₁ calculado para condiciones iniciales: 0.0 vs 0.0001"

end program pendulo_forzado
