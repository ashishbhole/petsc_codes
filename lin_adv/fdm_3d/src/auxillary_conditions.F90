module auxillary_conditions
#include <petsc/finclude/petscsys.h>
use double
use variables
implicit none
contains

subroutine initial_condition(xi_p, eta_p, zeta_p, fun)
  implicit none
  PetscScalar  :: xi_p, eta_p, zeta_p, fun
  fun = amplitude * exp(-alpha*((xi_p - xi_0)**2 + (eta_p - eta_0)**2 + (zeta_p - zeta_0)**2))
end subroutine initial_condition

subroutine exact_solution(xi_p, eta_p, zeta_p, fun)
  implicit none
  PetscScalar  :: xi_p, eta_p, zeta_p, fun
  real(dp)     :: xi_s, eta_s, zeta_s
  ! trace back along characteristics and wrap into the periodic domain
  xi_s   = xi_min   + modulo(xi_p   - speed_xi*final_time   - xi_min,   xi_max   - xi_min)
  eta_s  = eta_min  + modulo(eta_p  - speed_eta*final_time  - eta_min,  eta_max  - eta_min)
  zeta_s = zeta_min + modulo(zeta_p - speed_zeta*final_time - zeta_min, zeta_max - zeta_min)
  call initial_condition(xi_s, eta_s, zeta_s, fun)
end subroutine exact_solution

end module auxillary_conditions
