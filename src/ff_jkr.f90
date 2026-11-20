! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! JKR equilibrium contacts (--jkr-d0). One parameter carries the material
! physics: jkr_d0 = the JKR equilibrium overlap of an equal pair of
! unit-radius grains (Johnson, Kendall & Roberts 1971; conventions of
! Chokshi, Tielens & Hollenbach 1993 and Dominik & Tielens 1997:
! delta_0 = a_0^2 / (3R), gamma per surface, reduced modulus E*). Every
! contact is then constructed at the equilibrium distance
!
!     d_eq(i, j) = r_i + r_j - d0 (2 R_ij)^(1/3),   R_ij = r_i r_j / (r_i + r_j),
!
! which recovers the JKR formula exactly for every pair, so a JKR contact law
! sees a force-free aggregate - point-contact geometries start every contact
! on the attractive branch and contract/ring when handed to a mechanics code.
! Physically d0 = (3/2)^(1/3) (pi gamma / (E* a_u))^(2/3) with a_u the radius
! of one code unit (~1e-3 for 0.1 um silicates; the viewer has a calculator).
!
! The parameter is run-wide: the main program sets it once (jkr_set) before
! any aggregate is built, and the builders, the grid overlap tests and the
! checker read it. d0 = 0 (the default) keeps every code path bit-identical
! to the pre-JKR code: the plain radius sum, no fd_pow ever evaluated.
module ff_jkr
  use ff_kinds, only: dp
  use ff_fdlibm, only: fd_pow
  implicit none
  private
  public :: jkr_set, jkr_ceq, jkr_d0, jkr_cd, jkr_cd2

  real(dp), protected :: jkr_d0 = 0.0_dp   ! equilibrium overlap of an equal unit pair
  real(dp), protected :: jkr_cd = 2.0_dp   ! monodisperse contact distance 2 - d0
  real(dp), protected :: jkr_cd2 = 4.0_dp  ! its square
  real(dp), parameter :: THIRD = 1.0_dp / 3.0_dp

contains

  ! Set the run-wide d0 (once, before building; everything else only reads it).
  subroutine jkr_set(d0)
    real(dp), intent(in) :: d0
    jkr_d0 = d0
    jkr_cd = 2.0_dp - d0
    jkr_cd2 = jkr_cd * jkr_cd
  end subroutine jkr_set

  ! Equilibrium contact distance of two spheres: r_i + r_j for point contacts
  ! (d0 = 0: bit-identical to the pre-JKR path), else shortened by the JKR
  ! overlap d0 (2 R)^(1/3). fd_pow keeps the result bit-identical across
  ! platforms, like all geometry in this code.
  function jkr_ceq(ri, rj) result(d)
    real(dp), intent(in) :: ri, rj
    real(dp) :: d
    d = ri + rj
    if (jkr_d0 > 0.0_dp) d = d - jkr_d0 * fd_pow(2.0_dp * ri * rj / (ri + rj), THIRD)
  end function jkr_ceq

end module ff_jkr
