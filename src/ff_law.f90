! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Scaling law N = kf (Rg/a)^Df: default prefactor.
module ff_law
  use ff_kinds, only: dp
  implicit none
  private
  public :: kf_window, kf_auto

contains

  ! Default kf as a function of Df. A fixed kf cannot
  ! span Df = 1...3: a straight chain needs kf >= sqrt(3), a dense packing kf <~ 1.
  ! sigma > 1: correction for polydisperse monomers (fitted at sigma 1.2 and 1.4 only).
  pure function kf_auto(df, sigma) result(kf)
    real(dp), intent(in) :: df
    real(dp), intent(in), optional :: sigma
    real(dp) :: kf, ls, wl, wh
    if (df < 1.8_dp) then
      kf = 1.9_dp - 0.75_dp * (df - 1.0_dp)
    else
      kf = 1.3_dp - 0.25_dp * (df - 1.8_dp)
    end if
    if (.not. present(sigma)) return
    if (.not. (sigma > 1.0_dp)) return
    ls = log(sigma)
    wl = min(1.0_dp, max(0.0_dp, (1.8_dp - df) / 0.8_dp))
    wh = min(1.0_dp, max(0.0_dp, (df - 1.8_dp) / 1.2_dp))
    kf = kf * (1.0_dp + ls * (1.0_dp * wl - 1.4_dp * wh))
  end function kf_auto

  ! Workable k_f range (at least 98 % exact merges, or exact placements for particle-cluster),
  ! measured at N = 4096 with two seeds (table in docs/manual.md, section 3.4):
  ! bilinear interpolation of ln k_f limits over D_f (1.4, 1.8, 2.3, 2.6; clamped) and ln sigma_g
  ! (1, 1.45, 2, 2.5, 3; clamped). pc = .true.: particle-cluster, else the default builder.
  ! Coarse: limits uncertain by about one step of the measured k_f grid (0.1 ... 4); an upper
  ! limit of 4 means "at least 4" (end of the grid).
  subroutine kf_window(df, sigma, lo, hi, pc)
    real(dp), intent(in) :: df, sigma
    real(dp), intent(out) :: lo, hi
    logical, intent(in), optional :: pc
    real(dp), parameter :: dfs(4) = [1.4_dp, 1.8_dp, 2.3_dp, 2.6_dp]
    real(dp), parameter :: sgs(5) = [1.0_dp, 1.45_dp, 2.0_dp, 2.5_dp, 3.0_dp]
    ! rows: D_f; columns: sigma_g. Default builder (cluster-cluster / size ratio):
    !   sigma 1 measured (all D_f); 1.8 measured at all sigma; 2.3 at 1.45, 2, 3; 2.6 at 1.45, 2, 3;
    !   1.4 at 2, 3 (at 3 no k_f reaches 98 %: best 1.6, entry 1.0 - 1.6); others interpolated.
    real(dp), parameter :: klo_c(4, 5) = reshape([ &
         0.50_dp, 0.15_dp, 0.10_dp, 0.10_dp, &      ! sigma 1
         0.40_dp, 0.15_dp, 0.10_dp, 0.10_dp, &      ! sigma 1.45
         0.60_dp, 0.15_dp, 0.10_dp, 0.10_dp, &      ! sigma 2
         0.80_dp, 0.15_dp, 0.10_dp, 0.10_dp, &      ! sigma 2.5
         1.00_dp, 0.20_dp, 0.10_dp, 0.10_dp], [4, 5])
    real(dp), parameter :: khi_c(4, 5) = reshape([ &
         4.00_dp, 4.00_dp, 1.60_dp, 2.00_dp, &      ! sigma 1
         2.00_dp, 2.00_dp, 1.00_dp, 1.00_dp, &      ! sigma 1.45
         2.00_dp, 1.60_dp, 0.60_dp, 0.50_dp, &      ! sigma 2
         1.80_dp, 1.00_dp, 0.30_dp, 0.20_dp, &      ! sigma 2.5
         1.60_dp, 0.60_dp, 0.15_dp, 0.10_dp], [4, 5])
    ! particle-cluster: sigma 1, 2, 3 measured; 1.45 and 2.5 interpolated in ln sigma
    real(dp), parameter :: klo_p(4, 5) = reshape([ &
         0.50_dp, 0.10_dp, 0.10_dp, 0.10_dp, &      ! sigma 1
         0.64_dp, 0.10_dp, 0.10_dp, 0.10_dp, &      ! sigma 1.45 (interpolated)
         0.80_dp, 0.10_dp, 0.10_dp, 0.10_dp, &      ! sigma 2
         0.80_dp, 0.10_dp, 0.10_dp, 0.10_dp, &      ! sigma 2.5 (interpolated)
         0.80_dp, 0.10_dp, 0.10_dp, 0.10_dp], [4, 5])
    real(dp), parameter :: khi_p(4, 5) = reshape([ &
         4.00_dp, 4.00_dp, 3.00_dp, 2.00_dp, &      ! sigma 1
         2.76_dp, 2.76_dp, 1.48_dp, 0.95_dp, &      ! sigma 1.45 (interpolated)
         2.00_dp, 2.00_dp, 0.80_dp, 0.50_dp, &      ! sigma 2
         1.58_dp, 1.03_dp, 0.37_dp, 0.21_dp, &      ! sigma 2.5 (interpolated)
         1.30_dp, 0.60_dp, 0.20_dp, 0.10_dp], [4, 5])
    real(dp) :: x, y, tx, ty
    integer :: i, j
    logical :: p
    p = .false.
    if (present(pc)) p = pc
    x = min(max(df, dfs(1)), dfs(4)); y = log(min(max(sigma, sgs(1)), sgs(5)))
    i = 1
    do while (i < 3 .and. x > dfs(i + 1))
      i = i + 1
    end do
    j = 1
    do while (j < 4 .and. y > log(sgs(j + 1)))
      j = j + 1
    end do
    tx = (x - dfs(i)) / (dfs(i + 1) - dfs(i))
    ty = (y - log(sgs(j))) / (log(sgs(j + 1)) - log(sgs(j)))
    if (p) then
      lo = exp(bil(klo_p)); hi = exp(bil(khi_p))
    else
      lo = exp(bil(klo_c)); hi = exp(bil(khi_c))
    end if
  contains
    real(dp) function bil(k)
      real(dp), intent(in) :: k(4, 5)
      bil = (1 - tx) * (1 - ty) * log(k(i, j)) + tx * (1 - ty) * log(k(i + 1, j)) &
          + (1 - tx) * ty * log(k(i, j + 1)) + tx * ty * log(k(i + 1, j + 1))
    end function bil
  end subroutine kf_window

end module ff_law
