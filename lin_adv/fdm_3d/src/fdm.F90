module fdm
#include <petsc/finclude/petscsys.h>
#include <petsc/finclude/petscvec.h>
use double
use variables
implicit none
contains

! res = - (c_xi u_xi + c_eta u_eta + c_zeta u_zeta) at the owned points,
! ua is the ghosted local patch
subroutine finite_diffence_method(ua, res)
  implicit none
  PetscScalar :: ua(gist:gien,gjst:gjen,gkst:gken), res(ist:ien,jst:jen,kst:ken)
  ! Local variables

  res = 0.d0

  select case(trim(space_disc))
  case('CD2')
    call CD2(ua, res)
  case('CD4')
    call CD4(ua, res)
  case('CD6')
    call CD6(ua, res)
  case('CD8')
    call CD8(ua, res)
  case('LELE')
    call LELE(ua, res)
  case default
    print*, 'please select a finite difference method in space'
    print*, 'Available options: CD2, CD4, CD6, CD8, LELE'
    stop
  end select
end subroutine finite_diffence_method

subroutine CD2(ua, res)
  implicit none
  PetscScalar :: ua(gist:gien,gjst:gjen,gkst:gken), res(ist:ien,jst:jen,kst:ken)
  ! Local variables
  integer  :: i, j, k
  real(dp) :: idxi, ideta, idzeta

  idxi = 0.5d0/dxi; ideta = 0.5d0/deta; idzeta = 0.5d0/dzeta
  do k = kst, ken
  do j = jst, jen
  do i = ist, ien
     res(i,j,k) = - speed_xi   * (ua(i+1,j,k)-ua(i-1,j,k)) * idxi  &
                  - speed_eta  * (ua(i,j+1,k)-ua(i,j-1,k)) * ideta &
                  - speed_zeta * (ua(i,j,k+1)-ua(i,j,k-1)) * idzeta
  enddo
  enddo
  enddo
end subroutine CD2

subroutine CD4(ua, res)
  implicit none
  PetscScalar :: ua(gist:gien,gjst:gjen,gkst:gken), res(ist:ien,jst:jen,kst:ken)
  ! Local variables
  integer  :: i, j, k
  real(dp) :: idxi, ideta, idzeta, a_m2, a_m1, a_p1, a_p2

  a_m2 =  1.d0/12.d0
  a_m1 = -2.d0/3.d0
  a_p1 = - a_m1
  a_p2 = - a_m2
  idxi = 1.d0/dxi; ideta = 1.d0/deta; idzeta = 1.d0/dzeta
  do k = kst, ken
  do j = jst, jen
  do i = ist, ien
     res(i,j,k) = - speed_xi   * (a_m2*ua(i-2,j,k)+a_m1*ua(i-1,j,k)+a_p1*ua(i+1,j,k)+a_p2*ua(i+2,j,k)) * idxi  &
                  - speed_eta  * (a_m2*ua(i,j-2,k)+a_m1*ua(i,j-1,k)+a_p1*ua(i,j+1,k)+a_p2*ua(i,j+2,k)) * ideta &
                  - speed_zeta * (a_m2*ua(i,j,k-2)+a_m1*ua(i,j,k-1)+a_p1*ua(i,j,k+1)+a_p2*ua(i,j,k+2)) * idzeta
  enddo
  enddo
  enddo
end subroutine CD4

subroutine CD6(ua, res)
  implicit none
  PetscScalar :: ua(gist:gien,gjst:gjen,gkst:gken), res(ist:ien,jst:jen,kst:ken)
  ! Local variables
  integer  :: i, j, k
  real(dp) :: idxi, ideta, idzeta, a_m3, a_m2, a_m1, a_p1, a_p2, a_p3

  a_m3 = - 1.d0/60.d0
  a_m2 =   3.d0/20.d0
  a_m1 = - 3.d0/4.d0
  a_p1 = - a_m1
  a_p2 = - a_m2
  a_p3 = - a_m3
  idxi = 1.d0/dxi; ideta = 1.d0/deta; idzeta = 1.d0/dzeta
  do k = kst, ken
  do j = jst, jen
  do i = ist, ien
     res(i,j,k) = - speed_xi   * (a_m3*ua(i-3,j,k)+a_m2*ua(i-2,j,k)+a_m1*ua(i-1,j,k) &
                                 +a_p1*ua(i+1,j,k)+a_p2*ua(i+2,j,k)+a_p3*ua(i+3,j,k)) * idxi  &
                  - speed_eta  * (a_m3*ua(i,j-3,k)+a_m2*ua(i,j-2,k)+a_m1*ua(i,j-1,k) &
                                 +a_p1*ua(i,j+1,k)+a_p2*ua(i,j+2,k)+a_p3*ua(i,j+3,k)) * ideta &
                  - speed_zeta * (a_m3*ua(i,j,k-3)+a_m2*ua(i,j,k-2)+a_m1*ua(i,j,k-1) &
                                 +a_p1*ua(i,j,k+1)+a_p2*ua(i,j,k+2)+a_p3*ua(i,j,k+3)) * idzeta
  enddo
  enddo
  enddo
end subroutine CD6

subroutine CD8(ua, res)
  implicit none
  PetscScalar :: ua(gist:gien,gjst:gjen,gkst:gken), res(ist:ien,jst:jen,kst:ken)
  ! Local variables
  integer  :: i, j, k
  real(dp) :: idxi, ideta, idzeta, a_m4, a_m3, a_m2, a_m1, a_p1, a_p2, a_p3, a_p4

  a_m4 =   1.d0/280.d0
  a_m3 = - 4.d0/105.d0
  a_m2 =   1.d0/5.d0
  a_m1 = - 4.d0/5.d0
  a_p1 = - a_m1
  a_p2 = - a_m2
  a_p3 = - a_m3
  a_p4 = - a_m4
  idxi = 1.d0/dxi; ideta = 1.d0/deta; idzeta = 1.d0/dzeta
  do k = kst, ken
  do j = jst, jen
  do i = ist, ien
     res(i,j,k) = - speed_xi   * (a_m4*ua(i-4,j,k)+a_m3*ua(i-3,j,k)+a_m2*ua(i-2,j,k)+a_m1*ua(i-1,j,k) &
                                 +a_p1*ua(i+1,j,k)+a_p2*ua(i+2,j,k)+a_p3*ua(i+3,j,k)+a_p4*ua(i+4,j,k)) * idxi  &
                  - speed_eta  * (a_m4*ua(i,j-4,k)+a_m3*ua(i,j-3,k)+a_m2*ua(i,j-2,k)+a_m1*ua(i,j-1,k) &
                                 +a_p1*ua(i,j+1,k)+a_p2*ua(i,j+2,k)+a_p3*ua(i,j+3,k)+a_p4*ua(i,j+4,k)) * ideta &
                  - speed_zeta * (a_m4*ua(i,j,k-4)+a_m3*ua(i,j,k-3)+a_m2*ua(i,j,k-2)+a_m1*ua(i,j,k-1) &
                                 +a_p1*ua(i,j,k+1)+a_p2*ua(i,j,k+2)+a_p3*ua(i,j,k+3)+a_p4*ua(i,j,k+4)) * idzeta
  enddo
  enddo
  enddo
end subroutine CD8

subroutine LELE(ua, res)
  implicit none
  PetscScalar :: ua(gist:gien,gjst:gjen,gkst:gken), res(ist:ien,jst:jen,kst:ken)
  ! Local variables
  integer  :: i, j, k
  real(dp), dimension(gist:gien) :: uf_x, ud_x
  real(dp), dimension(gjst:gjen) :: uf_y, ud_y
  real(dp), dimension(gkst:gken) :: uf_z, ud_z
  real(dp) :: a_m1, a_0, a_p1, idxi, ideta, idzeta
  real(dp) :: b_m2, b_m1, b_0, b_p1, b_p2

  !interior nodes
  a_m1 = 1.d0/3.d0; a_0  = 1.d0; a_p1 = a_m1
  b_m2 = -1.d0/36.d0; b_m1 = -14.d0/18.d0; b_0  = 0.d0; b_p1 = - b_m1; b_p2 = - b_m2
  idxi = 1.d0/dxi; ideta = 1.d0/deta; idzeta = 1.d0/dzeta

  ! xi lines
  do k = kst, ken
  do j = jst, jen
     uf_x(:) = ua(:, j, k)
     call apply_compact_scheme(gist, gien, uf_x, ud_x, idxi, a_m1, a_0, a_p1, b_m2, b_m1, b_0, b_p1, b_p2)
     res(ist:ien, j, k) = res(ist:ien, j, k) + speed_xi * ud_x(ist:ien)
  enddo
  enddo
  ! eta lines
  do k = kst, ken
  do i = ist, ien
     uf_y(:) = ua(i, :, k)
     call apply_compact_scheme(gjst, gjen, uf_y, ud_y, ideta, a_m1, a_0, a_p1, b_m2, b_m1, b_0, b_p1, b_p2)
     res(i, jst:jen, k) = res(i, jst:jen, k) + speed_eta * ud_y(jst:jen)
  enddo
  enddo
  ! zeta lines
  do j = jst, jen
  do i = ist, ien
     uf_z(:) = ua(i, j, :)
     call apply_compact_scheme(gkst, gken, uf_z, ud_z, idzeta, a_m1, a_0, a_p1, b_m2, b_m1, b_0, b_p1, b_p2)
     res(i, j, kst:ken) = res(i, j, kst:ken) + speed_zeta * ud_z(kst:ken)
  enddo
  enddo
end subroutine LELE

! applies compact finite difference scheme in a chosen direction (returns minus the derivative)
subroutine apply_compact_scheme(st, en, uf, ud, idh, a_m1, a_0, a_p1, b_m2, b_m1, b_0, b_p1, b_p2)
  implicit none
  integer, intent(in) :: st, en
  PetscScalar, intent(in)  :: uf(st:en)
  PetscScalar, intent(out) :: ud(st:en)
  real(dp), intent(in)  :: idh, a_m1, a_0, a_p1, b_m2, b_m1, b_0, b_p1, b_p2
  ! Local variables
  integer        :: i
  real(dp), dimension(st:en) :: udia, dia, ldia, rhs

  udia = 0.d0 ; dia = 0.d0 ; ldia = 0.d0; rhs = 0.d0

  ldia(st) = 0.d0 ; dia(st) = 1.d0 ; udia(st) = 0.d0
  rhs(st) = - (uf(st+1) - uf(st)) * idh

  ldia(st+1) = 0.d0 ; dia(st+1)  = 1.d0 ; udia(st+1) = 0.d0
  rhs(st+1) = - 0.5d0 * (uf(st+2) - uf(st)) * idh

  do i = st+2, en-2
     ldia(i) = a_m1; dia(i) = a_0; udia(i) = a_p1
     rhs(i) = - ( b_m2 * uf(i-2) + b_m1 * uf(i-1) + b_0 * uf(i) + &
                  b_p1 * uf(i+1) + b_p2 * uf(i+2) ) * idh
  enddo

  ldia(en-1) = 0.d0 ; dia(en-1) = 1.d0 ; udia(en-1) = 0.d0
  rhs(en-1) = - 0.5d0 * (uf(en) - uf(en-2)) * idh

  ldia(en) = 0.d0 ; dia(en) = 1.d0 ; udia(en) = 0.d0
  rhs(en)  = - (uf(en) - uf(en-1)) * idh

  call tdma(ldia(st+1:en), dia(st:en), udia(st:en-1), rhs(st:en), ud(st:en), en-st+1)
end subroutine apply_compact_scheme

! Thomas algorithm to solve for tridiagonal matrix system
subroutine tdma(a3, b3, c3, d3, xa, N)
  implicit none
  integer, intent(in):: N
  real(dp), intent(in), dimension(2:N)  :: a3
  real(dp), intent(in), dimension(1:N-1):: c3
  real(dp), intent(in), dimension(1:N)  :: b3, d3
  PetscScalar, intent(out), dimension(1:N) :: xa
  real(dp), allocatable, dimension(:) :: beta1, gamma1
  integer :: i

  allocate(beta1(1:N),gamma1(1:N))
  beta1(1)=b3(1)
  gamma1(1)=d3(1)/b3(1)
  do i = 2, N
    beta1(i)  =   b3(i) - a3(i) * c3(i-1)/beta1(i-1)
    gamma1(i) = ( d3(i) - a3(i)*gamma1(i-1) ) / beta1(i)
  enddo
  xa(N) = gamma1(N)
  do i = N-1, 1, -1
    xa(i) = gamma1(i) - c3(i) * xa(i+1)/beta1(i)
  enddo
  deallocate(beta1, gamma1)
end subroutine TDMA

end module fdm
