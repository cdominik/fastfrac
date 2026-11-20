! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! mulberry32 pseudo-random number generator (32-bit state).
! Unsigned 32-bit arithmetic is emulated in int64; every intermediate value
! stays below 2**49, so nothing overflows.
module ff_rng
  use ff_kinds, only: dp, i8
  implicit none
  private
  public :: rng_t, rng_seed, rng_next

  integer(i8), parameter :: M32 = 4294967295_i8          ! 0xFFFFFFFF
  integer(i8), parameter :: INC = 1831565813_i8          ! 0x6D2B79F5
  real(dp), parameter :: TWO32 = 4294967296.0_dp

  type :: rng_t
    integer(i8) :: a = 0
  end type rng_t

contains

  ! Set the 32-bit state. The caller replaces a zero seed (e.g. by 1).
  subroutine rng_seed(r, s)
    type(rng_t), intent(out) :: r
    integer(i8), intent(in) :: s
    r%a = iand(s, M32)
  end subroutine rng_seed

  ! Low 32 bits of x*y for x, y in [0, 2**32)  (Math.imul, as unsigned bits).
  pure function imul32(x, y) result(p)
    integer(i8), intent(in) :: x, y
    integer(i8) :: p
    p = iand(x * iand(y, 65535_i8) + shiftl(iand(x * shiftr(y, 16), 65535_i8), 16), M32)
  end function imul32

  ! Uniform double in [0, 1).
  function rng_next(r) result(u)
    type(rng_t), intent(inout) :: r
    real(dp) :: u
    integer(i8) :: t
    r%a = iand(r%a + INC, M32)
    t = imul32(ieor(r%a, shiftr(r%a, 15)), ior(1_i8, r%a))
    t = ieor(iand(t + imul32(ieor(t, shiftr(t, 7)), ior(61_i8, t)), M32), t)
    u = real(ieor(t, shiftr(t, 14)), dp) / TWO32
  end function rng_next

end module ff_rng
