! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Kinds and shared constants.
module ff_kinds
  use, intrinsic :: iso_fortran_env, only: real64, int64, int32
  implicit none
  private
  public :: dp, i8, i4, PI, CONTACT, CONTACT2, FF_VERSION

  integer, parameter :: dp = real64
  integer, parameter :: i8 = int64
  integer, parameter :: i4 = int32

  ! pi rounded to double precision.
  real(dp), parameter :: PI = 3.141592653589793238462643383279_dp

  ! Monodisperse units: monomer radius a = 1, touching centres at distance 2.
  real(dp), parameter :: CONTACT = 2.0_dp
  real(dp), parameter :: CONTACT2 = 4.0_dp

  character(len=*), parameter :: FF_VERSION = '0.2.0'
end module ff_kinds
