module variables
#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscdm.h>
#include <petsc/finclude/petscdmda.h>
#include <petsc/finclude/petscvec.h>
#include <petsc/finclude/petscts.h>
! only PETSc types (DM, TS, Vec) are needed here: the *def module provides them
! without the large interface blocks, which keeps every module using 'variables' fast to compile
use petsctsdef
use double
implicit none

  ! constants
  real(dp)           :: pi = 4.d0*atan(1.d0), eps = 1.d-12
  PetscInt           :: one = 1, zero = 0

  PetscErrorCode     :: ierr
  PetscInt           :: rank, nproc
  
  DM                 :: da
  TS                 :: ts
  Vec                :: ug, ue
  TSType             :: time_scheme

  ! auxillary condition
  PetscReal          :: speed_xi = 1.d0, speed_eta = 1.d0    !xi = x and eta = y
  real(dp)           :: amplitude = 1.d0, alpha = 64.d0, xi_0 = 0.5d0, eta_0= 0.5d0
  
  PetscBool          :: petsc_ts
  character*64       :: space_disc
  integer            :: stencil_type         ! 1 for star, 2 for box
  PetscInt           :: stencil_width = 10

  PetscInt           :: N_xi = 100, N_eta = 100
  PetscReal          :: dxi, deta, xi_min=0.d0, xi_max=1.d0, eta_min=0.d0, eta_max=1.d0 !dxi =dx and deta = dy
  PetscReal          :: dt, cfl, time=0.d0, final_time
  PetscInt           :: ibeg, jbeg, N_xi_loc, N_eta_loc
  PetscInt           :: ibeg_ghosted, N_xi_loc_ghosted
  PetscInt           :: jbeg_ghosted, N_eta_loc_ghosted
  integer            :: ist, ien, gist, gien ! gist : ghosted ist and so on
  integer            :: jst, jen, gjst, gjen

  real(dp)           :: err_l2
  integer            :: iter, itmax=100, itsave=10
  integer            :: igridformat, iascii = 1, ihdf5 = 2
  
  ! if required, construct a user defined data type here
  type tsdata
     real(dp)        :: dummy
  end type tsdata

end module variables
