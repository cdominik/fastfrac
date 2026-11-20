! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Tunable cluster-cluster aggregation.
!
! Subclusters (about N^0.4 monomers, or ns) are grown with the tunable
! particle-cluster method, then merged in rounds: each round sorts the clusters
! by size (descending, stable) and merges neighbours 1+2, 3+4, ...; an odd one
! is carried to the next round. Each merge puts the centres of mass at
!   Gamma^2 = N^2/(N_A N_B) Rg^2 - N/N_B Rg_A^2 - N/N_A Rg_B^2,  Rg = (N/kf)^(1/Df),
! and constructs a touching, overlap-free orientation (contact circle + 12 spins
! about the contact axis, up to 160 attempts, then up to 7 relaxations of Gamma,
! then a ballistic approach that always succeeds).
!
! Random numbers and attempts:
!    One stream per merge, derived from (seed, round, pair), and one stream per
!    contact attempt; attempts at the first Gamma:
!    max(5000, N_A + N_B, 20 min(N_A, N_B)) (or --attempts): equal-size merges get
!    ~10 (N_A + N_B) (needed: up to 3.6 N at Df 2.5, N 32768; Thouy & Jullien reach
!    Df ~2.55 by unlimited retries), small pieces keep N_A + N_B, and small merges at
!    least 5000 (160 fails at Df 2.4). The attempts needed grow ~ N^0.3 (Df 1.5) to ~N (Df 2.5). Results do not depend
!    on the number of threads.
! Parallel (OpenMP): subcluster growth; the merges of a round when there are at
! least 2 per thread; otherwise the contact attempts of each merge (batches of 64).
!
! Merge tree: node k (1-based) has start, count (its monomers are
! pos(:, start:start+count-1) of the final aggregate), children a, b (0 for the
! leaves = initial subclusters), round (0 for leaves), Rg, Gamma target, Gamma
! actually used (distance of the two centres of mass), outcome
! (0 exact, 1 not exact: Gamma clamped or relaxed, 2 ballistic fallback, -1 leaf).
module ff_cca
  use ff_kinds, only: dp, i8, PI, CONTACT
  use ff_rng, only: rng_t, rng_seed, rng_next
  use ff_grid, only: grid_t, grid_init, grid_insert, grid_overlaps_mono, grid_free, grid_cell_slot, grid_head, &
                     GRID_CELL, grid_insert_r, grid_overlaps_r
  use ff_jkr, only: jkr_ceq, jkr_cd, jkr_cd2
  use ff_fdlibm, only: fd_sin, fd_cos, fd_pow, fd_acos, js_hypot3
  use ff_pc, only: pc_t, pc_init, pc_extend, pc_free
  use ff_progress, only: prog_on, prog_report, prog_tick, prog_ctx, prog_ctx_clear
  !$ use omp_lib, only: omp_get_max_threads, omp_in_parallel, omp_get_thread_num
  implicit none
  private
  public :: cca_result_t, cca_generate, cca_generate_ratio, cca_subcluster_size, CCA_MAX_DF, NTREECOL

  real(dp), parameter :: CCA_MAX_DF = 2.3_dp    ! above: equal-size merges miss the exact Gamma
  integer, parameter :: NTREECOL = 12

  ! Polydisperse size-ratio builder: smallest piece B (64: needed at sigma_g 3, D_f 2.5, N 1e5; 16
  ! suffices at sigma_g 1.45). Single particles and tiny pieces cannot meet
  ! the count form (their mass / count ratio fluctuates too much: a light piece needs a Gamma
  ! beyond reach); the chain then starts from a larger particle-cluster subcluster instead.
  integer, public :: ratio_nbmin_poly = 64

  type :: cluster_t
    integer :: n = 0
    real(dp), allocatable :: pos(:, :)
    ! polydisperse: radii (masses ~ r^3), total mass, largest |p| + r; rg2 mass-weighted
    real(dp), allocatable :: rad(:)
    real(dp) :: mass = 0.0_dp, rmaxr = 0.0_dp
    real(dp) :: mref = 1.0_dp     ! mean particle mass of the whole aggregate (mass form of the law)
    real(dp) :: rg2 = 0.0_dp, rmax = 0.0_dp
    integer :: node = 0
    ! centre of mass in the frame of pos (0 for centred clusters). Chains of merges keep A in a
    ! fixed frame so its grid can be kept; the contact code works in A's centred coordinates
    ! pos - off. Adding or subtracting 0 is exact, so centred clusters give identical results.
    real(dp) :: off(3) = 0.0_dp
  end type cluster_t

  type :: cca_result_t
    integer :: n = 0
    real(dp), allocatable :: pos(:, :)            ! (3, n), centre of mass at the origin
    real(dp), allocatable :: rad(:)               ! polydisperse: radii in the order of pos
    real(dp) :: rg = 0.0_dp
    integer :: nsub = 0, ns = 0, nmerge = 0, nexactmerge = 0, nballistic = 0
    integer :: ndecomp = 0, ngrown = 0          ! adaptive: decompositions, monomers added singly
    ! tree(NTREECOL, nnode): id start count a b round rg gamma_target gamma_used outcome attempts relax
    real(dp), allocatable :: tree(:, :)
    integer :: nnode = 0
    real(dp) :: dffit = 0.0_dp, kffit = 0.0_dp
    logical :: fitok = .false.
  end type cca_result_t

  ! Per (merge, Gamma) data shared by all attempts.
  type :: ctx_t
    real(dp), allocatable :: ra(:), sb(:)
    integer, allocatable :: canda(:)
    integer :: nca = 0
    type(grid_t) :: gb                 ! grid of B (for checking monomers near the contact first)
  end type ctx_t

contains

  ! True on OpenMP thread 0, and always without OpenMP. Replaces the !$omp master / masked
  ! construct, which is deprecated (master: newer gfortran warns) or not yet supported (masked:
  ! flang 18), depending on the compiler.
  logical function main_thread()
    main_thread = .true.
    !$ main_thread = omp_get_thread_num() == 0
  end function main_thread

  ! Automatic subcluster size: max(4, min(32, round(N^0.4))).
  integer function cca_subcluster_size(n)
    integer, intent(in) :: n
    cca_subcluster_size = max(4, min(32, int(floor(fd_pow(real(n, dp), 0.4_dp) + 0.5_dp))))
  end function cca_subcluster_size

  ! ---------- small vector / matrix helpers (matrices row-major, R(1:9) = R[0..8]) ----------
  subroutine perp_basis(u, e1, e2)
    real(dp), intent(in) :: u(3)
    real(dp), intent(out) :: e1(3), e2(3)
    real(dp) :: ax, ay, az, vx, vy, vz, vl
    ax = 1.0_dp; ay = 0.0_dp; az = 0.0_dp
    if (abs(u(1)) > 0.9_dp) then
      ax = 0.0_dp; ay = 1.0_dp
    end if
    vx = ay * u(3) - az * u(2); vy = az * u(1) - ax * u(3); vz = ax * u(2) - ay * u(1)
    vl = js_hypot3(vx, vy, vz)
    vx = vx / vl; vy = vy / vl; vz = vz / vl
    e1 = [vx, vy, vz]
    e2 = [u(2) * vz - u(3) * vy, u(3) * vx - u(1) * vz, u(1) * vy - u(2) * vx]
  end subroutine perp_basis

  function axis_angle(u, t) result(m)
    real(dp), intent(in) :: u(3), t
    real(dp) :: m(9), c, s, cc, x, y, z
    c = fd_cos(t); s = fd_sin(t); cc = 1.0_dp - c
    x = u(1); y = u(2); z = u(3)
    m = [c + x * x * cc, x * y * cc - z * s, x * z * cc + y * s, &
         y * x * cc + z * s, c + y * y * cc, y * z * cc - x * s, &
         z * x * cc - y * s, z * y * cc + x * s, c + z * z * cc]
  end function axis_angle

  pure function mul3(a, b) result(r)
    real(dp), intent(in) :: a(9), b(9)
    real(dp) :: r(9)
    integer :: i, j
    do i = 0, 2
      do j = 0, 2
        r(3 * i + j + 1) = a(3 * i + 1) * b(j + 1) + a(3 * i + 2) * b(3 + j + 1) + a(3 * i + 3) * b(6 + j + 1)
      end do
    end do
  end function mul3

  ! Rotation taking unit vector a onto unit vector b.
  function rot_from_to(a, b) result(m)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: m(9), c, ax(3), l, e1(3), e2(3)
    c = a(1) * b(1) + a(2) * b(2) + a(3) * b(3)
    if (c > 1.0_dp - 1.0e-12_dp) then
      m = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
      return
    end if
    if (c < -1.0_dp + 1.0e-12_dp) then
      call perp_basis(a, e1, e2)
      m = axis_angle(e1, PI)
      return
    end if
    ax = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
    l = js_hypot3(ax(1), ax(2), ax(3))
    m = axis_angle([ax(1) / l, ax(2) / l, ax(3) / l], fd_acos(c))
  end function rot_from_to

  function random_rotation(rng) result(m)
    type(rng_t), intent(inout) :: rng
    real(dp) :: m(9), z, ph, r, a1, a2
    z = 2.0_dp * rng_next(rng) - 1.0_dp
    ph = 2.0_dp * PI * rng_next(rng)
    r = sqrt(1.0_dp - z * z)
    a1 = 2.0_dp * PI * rng_next(rng)
    a2 = 2.0_dp * PI * rng_next(rng)
    m = mul3(axis_angle([r * fd_cos(ph), r * fd_sin(ph), z], a1), axis_angle([0.0_dp, 0.0_dp, 1.0_dp], a2))
  end function random_rotation

  pure subroutine place_b(pb, n, r, c, out)
    real(dp), intent(in) :: pb(:, :), r(9), c(3)
    integer, intent(in) :: n
    real(dp), intent(out) :: out(:, :)
    integer :: m
    real(dp) :: x, y, z
    do m = 1, n
      x = pb(1, m); y = pb(2, m); z = pb(3, m)
      out(1, m) = c(1) + r(1) * x + r(2) * y + r(3) * z
      out(2, m) = c(2) + r(4) * x + r(5) * y + r(6) * z
      out(3, m) = c(3) + r(7) * x + r(8) * y + r(9) * z
    end do
  end subroutine place_b

  ! Centre on the centre of mass; Rg^2 and the largest centre distance.
  subroutine centre(c)
    type(cluster_t), intent(inout) :: c
    real(dp) :: mx, my, mz, s2, r2, rmax, rn, m, rr, rmr
    integer :: i
    if (allocated(c%rad)) then                  ! polydisperse: mass-weighted (masses ~ r^3)
      rn = 0; mx = 0; my = 0; mz = 0
      do i = 1, c%n
        m = c%rad(i) ** 3
        rn = rn + m
        mx = mx + m * c%pos(1, i); my = my + m * c%pos(2, i); mz = mz + m * c%pos(3, i)
      end do
      mx = mx / rn; my = my / rn; mz = mz / rn
      s2 = 0; rmax = 0; rmr = 0
      do i = 1, c%n
        c%pos(1, i) = c%pos(1, i) - mx; c%pos(2, i) = c%pos(2, i) - my; c%pos(3, i) = c%pos(3, i) - mz
        r2 = c%pos(1, i) * c%pos(1, i) + c%pos(2, i) * c%pos(2, i) + c%pos(3, i) * c%pos(3, i)
        s2 = s2 + c%rad(i) ** 3 * r2
        if (r2 > rmax) rmax = r2
        rr = sqrt(r2) + c%rad(i)
        if (rr > rmr) rmr = rr
      end do
      c%mass = rn
      c%rg2 = s2 / rn
      c%rmax = sqrt(rmax)
      c%rmaxr = rmr
      return
    end if
    rn = real(c%n, dp)
    mx = 0; my = 0; mz = 0
    do i = 1, c%n
      mx = mx + c%pos(1, i); my = my + c%pos(2, i); mz = mz + c%pos(3, i)
    end do
    mx = mx / rn; my = my / rn; mz = mz / rn
    s2 = 0; rmax = 0
    do i = 1, c%n
      c%pos(1, i) = c%pos(1, i) - mx; c%pos(2, i) = c%pos(2, i) - my; c%pos(3, i) = c%pos(3, i) - mz
      r2 = c%pos(1, i) * c%pos(1, i) + c%pos(2, i) * c%pos(2, i) + c%pos(3, i) * c%pos(3, i)
      s2 = s2 + r2
      if (r2 > rmax) rmax = r2
    end do
    c%rg2 = s2 / rn
    c%rmax = sqrt(rmax)
  end subroutine centre

  ! True if B, rotated by r and centred at c, overlaps A. B's monomers are checked
  ! in the order given (near the contact first: fast rejection; the order does
  ! not change the result).
  logical function b_overlaps(grid, pa, pb, n, r, c, order)
    type(grid_t), intent(in) :: grid
    real(dp), intent(in) :: pa(:, :), pb(:, :), r(9), c(3)
    integer, intent(in) :: n
    integer, intent(in), optional :: order(:)
    integer :: mm, m
    real(dp) :: x, y, z
    b_overlaps = .true.
    do mm = 1, n
      m = mm
      if (present(order)) m = order(mm)
      x = pb(1, m); y = pb(2, m); z = pb(3, m)
      if (grid_overlaps_mono(grid, pa, c(1) + r(1) * x + r(2) * y + r(3) * z, &
                                        c(2) + r(4) * x + r(5) * y + r(6) * z, &
                                        c(3) + r(7) * x + r(8) * y + r(9) * z)) return
    end do
    b_overlaps = .false.
  end function b_overlaps

  ! ---------- contact construction ----------
  subroutine ctx_build(ctx, a, b, g)
    type(ctx_t), intent(out) :: ctx
    type(cluster_t), intent(in) :: a, b
    real(dp), intent(in) :: g
    integer :: i, j
    allocate(ctx%ra(a%n), ctx%sb(b%n), ctx%canda(a%n))
    do i = 1, a%n
      ctx%ra(i) = js_hypot3(a%pos(1, i) - a%off(1), a%pos(2, i) - a%off(2), a%pos(3, i) - a%off(3))
    end do
    do j = 1, b%n
      ctx%sb(j) = js_hypot3(b%pos(1, j), b%pos(2, j), b%pos(3, j))
    end do
    ctx%nca = 0
    if (allocated(a%rad)) then                  ! polydisperse: contact distance r_i + r_j
      do i = 1, a%n
        if (ctx%ra(i) >= g - b%rmaxr - a%rad(i) - 1.0e-9_dp .and. ctx%ra(i) <= g + b%rmaxr + a%rad(i) + 1.0e-9_dp) then
          ctx%nca = ctx%nca + 1; ctx%canda(ctx%nca) = i
        end if
      end do
    else
      do i = 1, a%n
        if (ctx%ra(i) >= g - b%rmax - 2.0_dp - 1.0e-9_dp .and. ctx%ra(i) <= g + b%rmax + 2.0_dp + 1.0e-9_dp) then
          ctx%nca = ctx%nca + 1; ctx%canda(ctx%nca) = i
        end if
      end do
    end if
    call grid_init(ctx%gb, GRID_CELL, b%n)
    do j = 1, b%n
      call grid_insert(ctx%gb, j, b%pos(1, j), b%pos(2, j), b%pos(3, j))
    end do
  end subroutine ctx_build

  ! B monomers in grid cells within NEAR_CELLS of monomer j's cell, j first.
  ! near grows as needed (small: a few hundred), so threads need no O(N_B) arrays.
  subroutine near_list(gb, b, j, near, nn)
    type(grid_t), intent(in) :: gb
    type(cluster_t), intent(in) :: b
    integer, intent(in) :: j
    integer, allocatable, intent(inout) :: near(:)
    integer, intent(out) :: nn
    integer, parameter :: NEAR_CELLS = 2      ! cells of size 4: monomers within ~8-12 of j
    integer :: ix, iy, iz, a1, a2, a3, m
    integer(i8) :: s
    integer, allocatable :: tmp(:)
    nn = 1; near(1) = j
    ix = int(floor(b%pos(1, j) / gb%cell)); iy = int(floor(b%pos(2, j) / gb%cell)); iz = int(floor(b%pos(3, j) / gb%cell))
    do a1 = -NEAR_CELLS, NEAR_CELLS
      do a2 = -NEAR_CELLS, NEAR_CELLS
        do a3 = -NEAR_CELLS, NEAR_CELLS
          s = grid_cell_slot(gb, ix + a1, iy + a2, iz + a3)
          if (s == 0) cycle
          m = grid_head(gb, s)
          do while (m /= 0)
            if (m /= j) then
              if (nn == size(near)) then
                allocate(tmp(2 * size(near))); tmp(1:nn) = near(1:nn)
                call move_alloc(tmp, near)
              end if
              nn = nn + 1; near(nn) = m
            end if
            m = gb%nxt(m)
          end do
        end do
      end do
    end do
  end subroutine near_list

  ! True if B (rotated by r, centre at c) is free of A. Monomers near the contact
  ! (near(1:nn)) are checked first, then all (the near ones again: harmless); the
  ! order affects only speed, not the result.
  logical function b_free(grid, a, b, r, c, near, nn)
    type(grid_t), intent(in) :: grid
    type(cluster_t), intent(in) :: a, b
    real(dp), intent(in) :: r(9), c(3)
    integer, intent(in) :: near(:), nn
    integer :: mm, m
    b_free = .false.
    do mm = 1, nn
      if (hit(near(mm))) return
    end do
    do m = 1, b%n
      if (hit(m)) return
    end do
    b_free = .true.
  contains
    logical function hit(k)
      integer, intent(in) :: k
      real(dp) :: x, y, z
      x = b%pos(1, k); y = b%pos(2, k); z = b%pos(3, k)
      if (allocated(a%rad)) then
        hit = grid_overlaps_r(grid, a%pos, a%rad, c(1) + r(1) * x + r(2) * y + r(3) * z + a%off(1), &
                              c(2) + r(4) * x + r(5) * y + r(6) * z + a%off(2), &
                              c(3) + r(7) * x + r(8) * y + r(9) * z + a%off(3), b%rad(k))
        return
      end if
      hit = grid_overlaps_mono(grid, a%pos, c(1) + r(1) * x + r(2) * y + r(3) * z + a%off(1), &
                                         c(2) + r(4) * x + r(5) * y + r(6) * z + a%off(2), &
                                         c(3) + r(7) * x + r(8) * y + r(9) * z + a%off(3))
    end function hit
  end function b_free

  ! One contact attempt.
  ! True if an overlap-free orientation was found: rotation rm, centre of B at c.
  logical function one_attempt(ctx, a, b, g, grid, rng, near, rm, c) result(ok)
    type(ctx_t), intent(in) :: ctx
    type(cluster_t), intent(in) :: a, b
    real(dp), intent(in) :: g
    type(grid_t), intent(in) :: grid
    type(rng_t), intent(inout) :: rng
    integer, allocatable, intent(inout) :: near(:)
    real(dp), intent(out) :: rm(9), c(3)
    integer :: i, j, jj, k, spins, nn
    real(dp) :: r, s, lo, hi, l, h, rho, p_i(3), u(3), x, h2, e1(3), e2(3), ph, dv(3), dl
    real(dp) :: w(3), r0(9), uu(3), x2, h2b, hb, f1(3), f2(3), ps, q(3), ph0, z, qq, cd, cd2
    logical :: has_w

    ok = .false.; rm = 0; c = 0
    i = ctx%canda(int(floor(rng_next(rng) * real(ctx%nca, dp))) + 1)
    r = ctx%ra(i)
    ! a B monomer that can geometrically reach monomer i at this centre distance
    ! (contact distance: the radius sum, or the JKR equilibrium distance, ff_jkr)
    j = 0; lo = 0; hi = 0
    cd = jkr_cd
    do k = 1, 24
      jj = int(floor(rng_next(rng) * real(b%n, dp))) + 1
      s = ctx%sb(jj)
      if (allocated(a%rad)) cd = jkr_ceq(a%rad(i), b%rad(jj))
      l = max(abs(s - cd), abs(g - r)); h = min(s + cd, g + r)
      if (l <= h) then
        j = jj; lo = l; hi = h; exit
      end if
    end do
    if (j == 0) return
    s = ctx%sb(j)
    cd2 = jkr_cd2
    if (allocated(a%rad)) cd2 = jkr_ceq(a%rad(i), b%rad(j)) ** 2
    rho = lo + rng_next(rng) * (hi - lo)
    p_i = a%pos(:, i) - a%off
    ! B's centre: |c| = G, |c - p_i| = rho
    if (r < 1.0e-9_dp) then
      z = 2.0_dp * rng_next(rng) - 1.0_dp
      ph = 2.0_dp * PI * rng_next(rng)
      qq = sqrt(1.0_dp - z * z)
      c = [g * qq * fd_cos(ph), g * qq * fd_sin(ph), g * z]
    else
      u = [p_i(1) / r, p_i(2) / r, p_i(3) / r]
      x = (g * g - rho * rho + r * r) / (2.0_dp * r)
      h2 = g * g - x * x
      if (h2 < 0.0_dp) return
      h = sqrt(h2)
      call perp_basis(u, e1, e2)
      ph = 2.0_dp * PI * rng_next(rng)
      c(1) = u(1) * x + h * (fd_cos(ph) * e1(1) + fd_sin(ph) * e2(1))
      c(2) = u(2) * x + h * (fd_cos(ph) * e1(2) + fd_sin(ph) * e2(2))
      c(3) = u(3) * x + h * (fd_cos(ph) * e1(3) + fd_sin(ph) * e2(3))
    end if
    ! contact point q: |q - p_i| = contact distance (2 - d0, or d_eq(r_i, r_j)), |q - c| = s
    dv = c - p_i
    dl = js_hypot3(dv(1), dv(2), dv(3))
    if (s < 1.0e-9_dp) then
      r0 = random_rotation(rng); has_w = .false.
    else
      if (dl < 1.0e-9_dp) return
      uu = [dv(1) / dl, dv(2) / dl, dv(3) / dl]
      x2 = (dl * dl + cd2 - s * s) / (2.0_dp * dl)
      h2b = cd2 - x2 * x2
      if (h2b < 0.0_dp) return
      hb = sqrt(h2b)
      call perp_basis(uu, f1, f2)
      ps = 2.0_dp * PI * rng_next(rng)
      q(1) = p_i(1) + uu(1) * x2 + hb * (fd_cos(ps) * f1(1) + fd_sin(ps) * f2(1))
      q(2) = p_i(2) + uu(2) * x2 + hb * (fd_cos(ps) * f1(2) + fd_sin(ps) * f2(2))
      q(3) = p_i(3) + uu(3) * x2 + hb * (fd_cos(ps) * f1(3) + fd_sin(ps) * f2(3))
      w = [(q(1) - c(1)) / s, (q(2) - c(2)) / s, (q(3) - c(3)) / s]
      r0 = rot_from_to([b%pos(1, j) / s, b%pos(2, j) / s, b%pos(3, j) / s], w)
      has_w = .true.
    end if
    call near_list(ctx%gb, b, j, near, nn)
    spins = merge(12, 1, has_w)
    ph0 = 2.0_dp * PI * rng_next(rng)
    do k = 0, spins - 1
      if (has_w) then
        rm = mul3(axis_angle(w, ph0 + real(k, dp) * 2.0_dp * PI / real(spins, dp)), r0)
      else
        rm = r0
      end if
      if (b_free(grid, a, b, rm, c, near, nn)) then
        ok = .true.; return
      end if
    end do
  end function one_attempt

  ! Try to put B (centre of mass at distance G from A's) in contact with A, no overlaps.
  ! Attempt t draws from its own stream seeded from (seedbase, relax, t);
  !   attempts run in parallel batches and the lowest successful t is taken,
  !   so the result does not depend on the number of threads.
  logical function try_contact(a, b, g, grid, attempts, out, cpos, nused, seedbase, relax) result(ok)
    type(cluster_t), intent(in) :: a, b
    real(dp), intent(in) :: g
    type(grid_t), intent(in) :: grid
    integer, intent(in) :: attempts, relax
    real(dp), intent(inout) :: out(:, :)
    real(dp), intent(out) :: cpos(3)
    integer, intent(out) :: nused
    integer(i8), intent(in) :: seedbase
    integer :: batch
    type(ctx_t) :: ctx
    integer, allocatable :: near(:)
    integer :: t, t0, t1, found, nser
    integer, parameter :: SERIAL_ATTEMPTS = 16
    real(dp) :: rm(9), c(3), best_rm(9), best_c(3)
    type(rng_t) :: arng
    integer(i8) :: s

    ok = .false.; cpos = 0; nused = 0
    call ctx_build(ctx, a, b, g)
    if (ctx%nca == 0) then
      call grid_free(ctx%gb); return
    end if

      found = huge(1)
      best_rm = 0; best_c = 0
      ! The first attempts serially: most merges succeed within a few attempts, and a parallel
      ! region per merge would cost more than it saves. Same result (lowest successful attempt).
      nser = min(attempts, SERIAL_ATTEMPTS)
      allocate(near(256))
      do t = 1, nser
        s = fmix32(ieor(seedbase, fmix32(int(relax, i8) * 1048576_i8 + t)))
        if (s == 0) s = 7
        call rng_seed(arng, s)
        if (one_attempt(ctx, a, b, g, grid, arng, near, rm, c)) then
          found = t; best_rm = rm; best_c = c
          exit
        end if
      end do
      deallocate(near)
      ! Batch size: any value gives the same result (the lowest successful attempt
      ! overall wins, all earlier batches having failed); larger batches keep many
      ! threads busy.
      batch = 64
      !$ if (.not. omp_in_parallel()) batch = max(64, 4 * omp_get_max_threads())
      ! One parallel region for all batches; work arrays once per thread. After each
      ! batch (barrier at end do) all threads see the same `found` and stop together.
      if (found == huge(1) .and. attempts > nser) then
      !$omp parallel private(near, t, t0, t1, rm, c, arng, s)
      allocate(near(256))
      do t0 = nser + 1, attempts, batch
        t1 = min(attempts, t0 + batch - 1)
        !$omp do schedule(dynamic, 1)
        do t = t0, t1
          if (t > found) cycle
          s = fmix32(ieor(seedbase, fmix32(int(relax, i8) * 1048576_i8 + t)))
          if (s == 0) s = 7
          call rng_seed(arng, s)
          if (one_attempt(ctx, a, b, g, grid, arng, near, rm, c)) then
            !$omp critical (ff_found)
            if (t < found) then
              found = t; best_rm = rm; best_c = c
            end if
            !$omp end critical (ff_found)
          end if
        end do
        !$omp end do
        if (main_thread()) call prog_tick(t1, relax)   ! like !$omp masked, without the construct
        if (found <= t1) exit
      end do
      deallocate(near)
      !$omp end parallel
      end if
      if (found < huge(1)) then
        nused = found
        call place_b(b%pos, b%n, best_rm, best_c, out)
        cpos = best_c; ok = .true.
      else
        nused = attempts
      end if
    call grid_free(ctx%gb)
  end function try_contact

  ! Fallback that always succeeds: bring B in along a random line until it touches A.
  subroutine ballistic_contact(a, b, grid, rng, out, cpos)
    type(cluster_t), intent(in) :: a, b
    type(grid_t), intent(in) :: grid
    type(rng_t), intent(inout) :: rng
    real(dp), intent(inout) :: out(:, :)
    real(dp), intent(out) :: cpos(3)
    real(dp) :: rm(9), z, ph, q, u(3), tfree, thit, tm
    integer :: k
    rm = random_rotation(rng)
    z = 2.0_dp * rng_next(rng) - 1.0_dp
    ph = 2.0_dp * PI * rng_next(rng)
    q = sqrt(1.0_dp - z * z)
    u = [q * fd_cos(ph), q * fd_sin(ph), z]
    tfree = a%rmax + b%rmax + 2.5_dp
    if (allocated(a%rad)) tfree = a%rmaxr + b%rmaxr + 0.5_dp
    thit = tfree
    do while (thit > 0.0_dp)
      if (hits(thit)) exit
      tfree = thit; thit = thit - 0.5_dp
    end do
    if (thit <= 0.0_dp) thit = 0.0_dp
    do k = 1, 30
      tm = (tfree + thit) / 2.0_dp
      if (hits(tm)) then
        thit = tm
      else
        tfree = tm
      end if
    end do
    cpos = [u(1) * tfree, u(2) * tfree, u(3) * tfree]
    call place_b(b%pos, b%n, rm, cpos, out)
  contains
    logical function hits(t)
      real(dp), intent(in) :: t
      integer :: mm
      real(dp) :: cc(3), x, y, z
      if (allocated(a%rad)) then
        cc = [u(1) * t, u(2) * t, u(3) * t] + a%off
        hits = .true.
        do mm = 1, b%n
          x = b%pos(1, mm); y = b%pos(2, mm); z = b%pos(3, mm)
          if (grid_overlaps_r(grid, a%pos, a%rad, cc(1) + rm(1) * x + rm(2) * y + rm(3) * z, &
                              cc(2) + rm(4) * x + rm(5) * y + rm(6) * z, &
                              cc(3) + rm(7) * x + rm(8) * y + rm(9) * z, b%rad(mm))) return
        end do
        hits = .false.
        return
      end if
      hits = b_overlaps(grid, a%pos, b%pos, b%n, rm, [u(1) * t, u(2) * t, u(3) * t] + a%off)
    end function hits
  end subroutine ballistic_contact

  ! Default-mode fallback: bring B in along a random line from far away and stop at
  ! the exact first contact. In coordinates (e1, e2, u) with u the approach
  ! direction, B monomer q touches A monomer p when their lateral distance d < 2
  ! and t = p_u - q_u + sqrt(4 - d^2); the first contact is the largest such t.
  ! A is binned by its projection on the (e1, e2) plane (2-D cells of size 2).
  ! Cost O(N_A + N_B), parallel, deterministic (max is exact). If the line misses
  ! A entirely, another direction is drawn.
  subroutine ballistic_exact(a, b, rng, out, cpos)
    type(cluster_t), intent(in) :: a, b
    type(rng_t), intent(inout) :: rng
    real(dp), intent(inout) :: out(:, :)
    real(dp), intent(out) :: cpos(3)
    real(dp) :: rm(9), z, ph, q, u(3), e1(3), e2(3), tmax, qx, qy, qz, x, y, zz, d2
    real(dp), allocatable :: pa(:, :), za(:)
    type(grid_t) :: g2
    integer :: i, m, ix, iy, a1, a2, k
    integer(i8) :: s
    allocate(pa(3, a%n), za(a%n))
    do
      rm = random_rotation(rng)
      z = 2.0_dp * rng_next(rng) - 1.0_dp
      ph = 2.0_dp * PI * rng_next(rng)
      q = sqrt(1.0_dp - z * z)
      u = [q * fd_cos(ph), q * fd_sin(ph), z]
      call perp_basis(u, e1, e2)
      do i = 1, a%n     ! (q, qy, qz reused below as A's centred coordinates)
        q = a%pos(1, i) - a%off(1); qy = a%pos(2, i) - a%off(2); qz = a%pos(3, i) - a%off(3)
        pa(1, i) = q * e1(1) + qy * e1(2) + qz * e1(3)
        pa(2, i) = q * e2(1) + qy * e2(2) + qz * e2(3)
        pa(3, i) = 0.0_dp
        za(i) = q * u(1) + qy * u(2) + qz * u(3)
      end do
      call grid_init(g2, 2.0_dp, a%n)
      do i = 1, a%n
        call grid_insert(g2, i, pa(1, i), pa(2, i), 0.0_dp)
      end do
      tmax = -huge(1.0_dp)
      !$omp parallel do schedule(static) reduction(max:tmax) &
      !$omp   private(m, x, y, zz, qx, qy, qz, ix, iy, a1, a2, s, k, d2)
      do m = 1, b%n
        x = rm(1) * b%pos(1, m) + rm(2) * b%pos(2, m) + rm(3) * b%pos(3, m)
        y = rm(4) * b%pos(1, m) + rm(5) * b%pos(2, m) + rm(6) * b%pos(3, m)
        zz = rm(7) * b%pos(1, m) + rm(8) * b%pos(2, m) + rm(9) * b%pos(3, m)
        qx = x * e1(1) + y * e1(2) + zz * e1(3)
        qy = x * e2(1) + y * e2(2) + zz * e2(3)
        qz = x * u(1) + y * u(2) + zz * u(3)
        ix = int(floor(qx / 2.0_dp)); iy = int(floor(qy / 2.0_dp))
        do a1 = -1, 1
          do a2 = -1, 1
            s = grid_cell_slot(g2, ix + a1, iy + a2, 0)
            if (s == 0) cycle
            k = grid_head(g2, s)
            do while (k /= 0)
              d2 = (pa(1, k) - qx)**2 + (pa(2, k) - qy)**2
              if (d2 < jkr_cd2) tmax = max(tmax, za(k) - qz + sqrt(jkr_cd2 - d2))
              k = g2%nxt(k)
            end do
          end do
        end do
      end do
      !$omp end parallel do
      call grid_free(g2)
      if (tmax > -huge(1.0_dp)) exit
    end do
    cpos = [u(1) * tmax, u(2) * tmax, u(3) * tmax]
    call place_b(b%pos, b%n, rm, cpos, out)
  end subroutine ballistic_exact

  ! Merge two clusters into c. outcome: 0 exact, 1 not exact, 2 ballistic.
  ! exact_only: no relaxation and no ballistic fallback; outcome -9 if the exact Gamma
  ! cannot be met (the caller then decomposes B).
  subroutine merge_clusters(a_in, b_in, df, kf, rng, attempts0, seedbase, c, gtarget, gused, outcome, natt, relaxlev, &
                            exact_only)
    type(cluster_t), intent(inout), target :: a_in, b_in
    real(dp), intent(in) :: df, kf
    type(rng_t), intent(inout) :: rng
    type(cluster_t), intent(out) :: c
    real(dp), intent(out) :: gtarget, gused
    integer, intent(out) :: outcome
    integer, intent(in) :: attempts0          ! attempts at the first Gamma
    integer(i8), intent(in) :: seedbase       ! seeds the per-attempt streams (see try_contact)
    integer, intent(out) :: natt, relaxlev    ! attempts used in total; relaxation level (8 = ballistic)
    logical, intent(in), optional :: exact_only
    logical :: only
    type(cluster_t), pointer :: a, b
    type(grid_t) :: grid
    real(dp) :: rn, rgt2, g2, gmax, g, cpos(3)
    real(dp), allocatable :: out(:, :)
    logical :: exact, placed
    integer :: relax, i, nu, att

    natt = 0; relaxlev = 8
    if (b_in%n > a_in%n) then
      a => b_in; b => a_in
    else
      a => a_in; b => b_in
    end if
    if (allocated(a%rad)) then
      call gamma_poly(a, b, df, kf, g2, gmax)
    else
      rn = real(a%n + b%n, dp)
      rgt2 = fd_pow(rn / kf, 2.0_dp / df)
      g2 = (rn * rn / (real(a%n, dp) * real(b%n, dp))) * rgt2 - (rn / real(b%n, dp)) * a%rg2 &
           - (rn / real(a%n, dp)) * b%rg2
      gmax = a%rmax + b%rmax + jkr_cd - 1.0e-6_dp
    end if
    g = 0.0_dp
    if (g2 > 0.0_dp) g = sqrt(g2)
    gtarget = g
    exact = g <= gmax
    if (.not. exact) g = gmax
    only = .false.
    if (present(exact_only)) only = exact_only
    if (only .and. .not. exact) then
      outcome = -9; gused = 0; c%node = 0
      return
    end if

    call grid_init(grid, GRID_CELL, a%n)
    if (allocated(a%rad)) then
      do i = 1, a%n
        call grid_insert_r(grid, i, a%pos(1, i), a%pos(2, i), a%pos(3, i), a%rad(i))
      end do
    else
      do i = 1, a%n
        call grid_insert(grid, i, a%pos(1, i), a%pos(2, i), a%pos(3, i))
      end do
    end if
    allocate(out(3, b%n))
    placed = .false.
    outcome = 0
    att = attempts0
    if (att <= 0) att = auto_attempts(a%n, b%n)
    do relax = 0, 7
      placed = try_contact(a, b, g, grid, merge(80, att, relax > 0), out, cpos, nu, seedbase, relax)
      natt = natt + nu
      if (placed) then
        relaxlev = relax; exit
      end if
      if (only) then
        outcome = -9; gused = 0; c%node = 0
        call grid_free(grid)
        return
      end if
      exact = .false.
      if (g > 0.6_dp * gmax) then
        g = g * 0.96_dp
      else
        g = g * 1.06_dp + 0.3_dp
      end if
    end do
    if (.not. placed) then
      if (allocated(a%rad)) then
        call ballistic_contact(a, b, grid, rng, out, cpos)       ! polydisperse
      else
        call ballistic_exact(a, b, rng, out, cpos)
      end if
      exact = .false.
      outcome = 2
    else if (.not. exact) then
      outcome = 1
    end if
    gused = js_hypot3(cpos(1), cpos(2), cpos(3))
    call grid_free(grid)

    c%n = a%n + b%n
    allocate(c%pos(3, c%n))
    do i = 1, a%n
      c%pos(:, i) = a%pos(:, i) - a%off
    end do
    c%pos(:, a%n + 1:c%n) = out
    if (allocated(a%rad)) then
      allocate(c%rad(c%n))
      c%rad(1:a%n) = a%rad(1:a%n); c%rad(a%n + 1:c%n) = b%rad(1:b%n)
      c%mref = a%mref
    end if
    call centre(c)
    ! remember which child came first (A = the larger one)
    c%node = 0
    if (associated(a, b_in)) c%node = -1
  end subroutine merge_clusters

  ! Merge B into A, where A is a chain cluster: positions in a fixed frame with room to grow
  ! (a%pos(:, 1:a%n), capacity size(a%pos, 2)), centre of mass a%off, R_g^2 a%rg2, largest
  ! centre distance a%rmax, its grid kept between merges, sums = [sum x, sum y, sum z,
  ! sum |p|^2] in that frame. On success B's monomers are appended to A and to the grid and
  ! the moments are updated (no copy, re-centring or grid rebuild of A). Same Gamma, contact
  ! construction and fallbacks as merge_clusters (exact_only: outcome -9 on failure).
  subroutine merge_chain(a, b, grid, sums, df, kf, rng, attempts0, seedbase, gtarget, gused, outcome, natt, &
                         relaxlev, exact_only)
    type(cluster_t), intent(inout) :: a
    type(cluster_t), intent(in) :: b
    type(grid_t), intent(inout) :: grid
    real(dp), intent(inout) :: sums(4)
    real(dp), intent(in) :: df, kf
    type(rng_t), intent(inout) :: rng
    integer, intent(in) :: attempts0
    integer(i8), intent(in) :: seedbase
    real(dp), intent(out) :: gtarget, gused
    integer, intent(out) :: outcome, natt, relaxlev
    logical, intent(in) :: exact_only
    real(dp) :: rn, rgt2, g2, gmax, g, cpos(3), p(3), d2, r2max, rk
    real(dp), allocatable :: out(:, :)
    logical :: exact, placed
    integer :: relax, i, nu, att, n0
    natt = 0; relaxlev = 8; outcome = 0; gused = 0
    if (allocated(a%rad)) then
      call gamma_poly(a, b, df, kf, g2, gmax)
    else
      rn = real(a%n + b%n, dp)
      rgt2 = fd_pow(rn / kf, 2.0_dp / df)
      g2 = (rn * rn / (real(a%n, dp) * real(b%n, dp))) * rgt2 - (rn / real(b%n, dp)) * a%rg2 &
           - (rn / real(a%n, dp)) * b%rg2
      gmax = a%rmax + b%rmax + jkr_cd - 1.0e-6_dp
    end if
    g = 0.0_dp
    if (g2 > 0.0_dp) g = sqrt(g2)
    gtarget = g
    exact = g <= gmax
    if (.not. exact) g = gmax
    if (exact_only .and. .not. exact) then
      outcome = -9; return
    end if
    allocate(out(3, b%n))
    placed = .false.
    att = attempts0
    if (att <= 0) att = auto_attempts(a%n, b%n)
    do relax = 0, 7
      placed = try_contact(a, b, g, grid, merge(80, att, relax > 0), out, cpos, nu, seedbase, relax)
      natt = natt + nu
      if (placed) then
        relaxlev = relax; exit
      end if
      if (exact_only) then
        outcome = -9; return
      end if
      exact = .false.
      if (g > 0.6_dp * gmax) then
        g = g * 0.96_dp
      else
        g = g * 1.06_dp + 0.3_dp
      end if
    end do
    if (.not. placed) then
      if (allocated(a%rad)) then
        call ballistic_contact(a, b, grid, rng, out, cpos)
      else
        call ballistic_exact(a, b, rng, out, cpos)
      end if
      exact = .false.
      outcome = 2
    else if (.not. exact) then
      outcome = 1
    end if
    gused = js_hypot3(cpos(1), cpos(2), cpos(3))
    if (allocated(a%rad)) then
      call append_poly(a, b, grid, sums, out)
      return
    end if
    ! append B (A-centred coordinates -> A's frame), update grid and moments
    n0 = a%n
    if (n0 + b%n > size(a%pos, 2)) error stop 'ff_cca: chain capacity exceeded'
    do i = 1, b%n
      p = out(:, i) + a%off
      a%pos(:, n0 + i) = p
      call grid_insert(grid, n0 + i, p(1), p(2), p(3))
      sums(1:3) = sums(1:3) + p
      sums(4) = sums(4) + p(1) * p(1) + p(2) * p(2) + p(3) * p(3)
    end do
    a%n = n0 + b%n
    rk = real(a%n, dp)
    a%off = sums(1:3) / rk
    a%rg2 = max(0.0_dp, sums(4) / rk - (a%off(1) ** 2 + a%off(2) ** 2 + a%off(3) ** 2))
    r2max = 0.0_dp
    do i = 1, a%n
      d2 = (a%pos(1, i) - a%off(1)) ** 2 + (a%pos(2, i) - a%off(2)) ** 2 + (a%pos(3, i) - a%off(3)) ** 2
      if (d2 > r2max) r2max = d2
    end do
    a%rmax = sqrt(r2max)
  end subroutine merge_chain

  ! Polydisperse Gamma: law in count form for every merged cluster, N = kf R_g^Df (r_p,geo = 1),
  ! with the mass-weighted R_g of the centres (masses ~ r^3):
  !   M^2 R_g^2 = M (m_A R_A^2 + m_B R_B^2) + Gamma^2 m_A m_B.
  ! (A global mass form N_eff = M / mref fails for broad size distributions: subclusters of
  ! typical particles have N_eff << N and are far too large for it. Particle-cluster subclusters
  ! use the mass form with their own mean mass instead, which ends in the count form.)
  ! largest reachable centre distance: rmaxr_A + rmaxr_B (|p| + r).
  subroutine gamma_poly(a, b, df, kf, g2, gmax)
    type(cluster_t), intent(in) :: a, b
    real(dp), intent(in) :: df, kf
    real(dp), intent(out) :: g2, gmax
    real(dp) :: mt, rgt2
    mt = a%mass + b%mass
    rgt2 = fd_pow(real(a%n + b%n, dp) / kf, 2.0_dp / df)
    g2 = (mt * mt * rgt2 - mt * (a%mass * a%rg2 + b%mass * b%rg2)) / (a%mass * b%mass)
    gmax = a%rmaxr + b%rmaxr - 1.0e-6_dp
  end subroutine gamma_poly

  ! Polydisperse chain merge: append B (A-centred coordinates out) to A's fixed frame, with
  ! radii; sums = [sum m x, sum m y, sum m z, sum m |p|^2], a%mass the total mass.
  subroutine append_poly(a, b, grid, sums, out)
    type(cluster_t), intent(inout) :: a
    type(cluster_t), intent(in) :: b
    type(grid_t), intent(inout) :: grid
    real(dp), intent(inout) :: sums(4)
    real(dp), intent(in) :: out(:, :)
    real(dp) :: p(3), m, d2, rr, rmr, r2max
    integer :: i, n0
    n0 = a%n
    if (n0 + b%n > size(a%pos, 2)) error stop 'ff_cca: chain capacity exceeded'
    do i = 1, b%n
      p = out(:, i) + a%off
      a%pos(:, n0 + i) = p
      a%rad(n0 + i) = b%rad(i)
      call grid_insert_r(grid, n0 + i, p(1), p(2), p(3), b%rad(i))
      m = b%rad(i) ** 3
      sums(1:3) = sums(1:3) + m * p
      sums(4) = sums(4) + m * (p(1) * p(1) + p(2) * p(2) + p(3) * p(3))
      a%mass = a%mass + m
    end do
    a%n = n0 + b%n
    a%off = sums(1:3) / a%mass
    a%rg2 = max(0.0_dp, sums(4) / a%mass - (a%off(1) ** 2 + a%off(2) ** 2 + a%off(3) ** 2))
    r2max = 0.0_dp; rmr = 0.0_dp
    do i = 1, a%n
      d2 = (a%pos(1, i) - a%off(1)) ** 2 + (a%pos(2, i) - a%off(2)) ** 2 + (a%pos(3, i) - a%off(3)) ** 2
      if (d2 > r2max) r2max = d2
      rr = sqrt(d2) + a%rad(i)
      if (rr > rmr) rmr = rr
    end do
    a%rmax = sqrt(r2max); a%rmaxr = rmr
  end subroutine append_poly

  ! Automatic attempt budget at the exact Gamma (see the header).
  pure integer function auto_attempts(na, nb)
    integer, intent(in) :: na, nb
    auto_attempts = int(min(2000000000_i8, max(5000_i8, int(na, i8) + nb, 20_i8 * min(na, nb))))
  end function auto_attempts

  ! 32-bit mixer (murmur3 finalizer) for deriving per-merge seeds.
  pure integer(i8) function fmix32(h0) result(h)
    integer(i8), intent(in) :: h0
    integer(i8), parameter :: M32 = 4294967295_i8
    h = iand(h0, M32)
    h = ieor(h, shiftr(h, 16)); h = mul32(h, 2246822507_i8)
    h = ieor(h, shiftr(h, 13)); h = mul32(h, 3266489909_i8)
    h = ieor(h, shiftr(h, 16))
  contains
    pure integer(i8) function mul32(x, y)
      integer(i8), intent(in) :: x, y
      mul32 = iand(x * iand(y, 65535_i8) + shiftl(iand(x * shiftr(y, 16), 65535_i8), 16), M32)
    end function mul32
  end function fmix32

  ! Stable sort of idx(1:m) by size descending.
  subroutine sort_by_size(cl, idx, m)
    type(cluster_t), intent(in) :: cl(:)
    integer, intent(inout) :: idx(:)
    integer, intent(in) :: m
    integer, allocatable :: tmp(:)
    integer :: width, lo, mid, hi, i, j, k
    allocate(tmp(m))
    width = 1
    do while (width < m)
      lo = 1
      do while (lo <= m)
        mid = min(lo + width - 1, m); hi = min(lo + 2 * width - 1, m)
        i = lo; j = mid + 1; k = lo
        do while (i <= mid .and. j <= hi)
          if (cl(idx(j))%n > cl(idx(i))%n) then
            tmp(k) = idx(j); j = j + 1
          else
            tmp(k) = idx(i); i = i + 1
          end if
          k = k + 1
        end do
        do while (i <= mid)
          tmp(k) = idx(i); i = i + 1; k = k + 1
        end do
        do while (j <= hi)
          tmp(k) = idx(j); j = j + 1; k = k + 1
        end do
        lo = lo + 2 * width
      end do
      idx(1:m) = tmp(1:m)
      width = 2 * width
    end do
  end subroutine sort_by_size

  ! Build an aggregate of n monomers. ns <= 0: automatic subcluster size.
  ! progress > 0: print progress lines (ff_progress): subcluster phase and each round equally.
  subroutine cca_generate(n, df, kf, seed, ns_in, res, progress, attempts, adaptive, radii)
    use, intrinsic :: iso_fortran_env, only: output_unit
    integer, intent(in) :: n, ns_in
    real(dp), intent(in) :: df, kf
    integer(i8), intent(in) :: seed
    type(cca_result_t), intent(out) :: res
    integer, intent(in), optional :: progress
    integer, intent(in), optional :: attempts      ! attempts at the first Gamma (default 160)
    logical, intent(in), optional :: adaptive      ! decompose B along its tree when A + B fails
    real(dp), intent(in), optional :: radii(:)     ! polydisperse: radii of all n particles
    type(cluster_t), allocatable :: cl(:)
    integer :: off
    real(dp) :: mref
    logical :: adapt
    integer :: kpiece, cap
    integer(i8) :: base
    integer, allocatable :: idx(:), nxt(:)
    type(pc_t) :: g
    type(rng_t) :: rng, mrng
    integer(i8) :: s32, ms
    integer :: ns, m, k, nact, nn, round, pair, nnode, every, outcome, ia, ib, first
    integer :: att0, natt, rlev, npair, nthr, node, nrounds, nsubdone, npdone, mine
    integer(i8) :: ptotal
    integer(i8), parameter :: PUNIT = 1000
    character(len=160) :: ptxt
    real(dp) :: gt, gu
    real(dp), allocatable :: tree(:, :)
    type(cluster_t) :: merged

    every = 0
    if (present(progress)) every = progress
    att0 = 0                                     ! 0: automatic (auto_attempts)
    if (present(attempts)) att0 = attempts
    s32 = iand(seed, 4294967295_i8)
    ms = iand(ieor(s32, 2654435769_i8), 4294967295_i8)        ! seed xor 0x9e3779b9
    if (ms == 0) ms = 7
    call rng_seed(rng, ms)
    ns = ns_in
    if (ns <= 0) ns = cca_subcluster_size(n)
    ns = max(2, ns)
    res%n = n; res%ns = ns
    mref = 1.0_dp
    if (present(radii)) mref = sum(radii(1:n) ** 3) / real(n, dp)

    if (n <= 2 * ns) then
      m = 1
    else
      m = int(floor(real(n, dp) / real(ns, dp) + 0.5_dp))
    end if
    res%nsub = m
    nnode = 2 * m - 1
    adapt = .false.
    if (present(adaptive)) adapt = adaptive
    ! adaptive: every original node is merged as a piece or dissolved once, plus at most one
    ! "grown by monomers" node per leaf
    cap = nnode
    if (adapt) cap = 2 * nnode + m + 8          ! grows if needed (ensure_cap)
    allocate(tree(NTREECOL, cap)); tree = 0
    allocate(cl(cap), idx(m), nxt(m))
    ! progress: the subcluster phase and each merge round count PUNIT units each
    nrounds = 0; k = m
    do while (k > 1)
      k = (k + 1) / 2; nrounds = nrounds + 1
    end do
    ptotal = PUNIT * int(nrounds + 1, i8)
    call prog_on(every > 0)
    nsubdone = 0

    ! Subclusters (leaves), independent: in parallel (results do not depend on threads).
    !$omp parallel do schedule(dynamic, 1) private(k, nn, g, off)
    do k = 1, m
      nn = n / m
      if (k - 1 < mod(n, m)) nn = nn + 1
      off = (k - 1) * (n / m) + min(k - 1, mod(n, m))     ! leaf k: radii(off+1 : off+nn)
      if (present(radii)) then
        call pc_init(g, df, kf, merge(seed, s32 + 7919_i8 * k, m == 1), nn, &
                     radii=radii(off + 1:off + nn))
      else if (m == 1) then
        call pc_init(g, df, kf, seed, nn)
      else
        call pc_init(g, df, kf, s32 + 7919_i8 * k, nn)
      end if
      call pc_extend(g, nn)
      cl(k)%n = nn
      allocate(cl(k)%pos(3, nn))
      cl(k)%pos = g%pos(:, 1:nn)
      if (present(radii)) then
        allocate(cl(k)%rad(nn)); cl(k)%rad = g%rad(1:nn); cl(k)%mref = mref
      end if
      call pc_free(g)
      call centre(cl(k))
      cl(k)%node = k
      tree(:, k) = [real(k, dp), 0.0_dp, real(nn, dp), 0.0_dp, 0.0_dp, 0.0_dp, sqrt(cl(k)%rg2), &
                    0.0_dp, 0.0_dp, -1.0_dp, 0.0_dp, -1.0_dp]
      !$omp atomic capture
      nsubdone = nsubdone + 1
      mine = nsubdone
      !$omp end atomic
      if (every > 0 .and. (mod(mine, max(1, m / 200)) == 0 .or. mine == m)) then
        write(ptxt, '(a,i0,a,i0)') 'subclusters ', mine, ' / ', m
        call prog_report(PUNIT * mine / m, ptotal, trim(ptxt))
      end if
    end do
    !$omp end parallel do
    do k = 1, m
      idx(k) = k
    end do

    ! Merge rounds. Default mode: the merges of a round are independent (own random
    ! streams) and run in parallel when there are enough of them; otherwise the
    ! attempts within each merge run in parallel (inner parallel region).
    nact = m; nnode = m; round = 0
    if (adapt) then
      do while (nact > 1)
        round = round + 1
        call sort_by_size(cl, idx, nact)
        npair = nact / 2
        do pair = 1, npair
          ia = idx(2 * pair - 1); ib = idx(2 * pair)
          call prog_ctx(PUNIT * round + PUNIT * (pair - 1) / npair, ptotal, round, nrounds, pair, npair, &
                        int(cl(ia)%n + cl(ib)%n, i8))
          base = fmix32(ieor(fmix32(s32 + 1013904223_i8), fmix32(int(round, i8) * 65536_i8 + pair)))
          kpiece = 0
          call absorb(ia, ib)
          nxt(pair) = ia
          if (every > 0) then
            write(ptxt, '(a,i0,a,i0,a,i0,a,i0,a,i0)') 'round ', round, ' / ', nrounds, ' · merges ', pair, ' / ', npair, &
                 ' · decompositions ', res%ndecomp
            call prog_report(PUNIT * round + PUNIT * pair / npair, ptotal, trim(ptxt))
          end if
        end do
        call prog_ctx_clear()
        pair = npair
        if (mod(nact, 2) == 1) then
          pair = pair + 1
          nxt(pair) = idx(nact)
        end if
        nact = pair
        idx(1:nact) = nxt(1:nact)
      end do
    end if
    do while (nact > 1)
      round = round + 1
      call sort_by_size(cl, idx, nact)
      npair = nact / 2
      nthr = 1
      !$ nthr = omp_get_max_threads()
      npdone = 0
      !$omp parallel do schedule(dynamic, 1) if (npair >= 2 * nthr) &
      !$omp   private(pair, ia, ib, ms, mrng, merged, gt, gu, outcome, natt, rlev, first, node, mine, ptxt)
      do pair = 1, npair
        ia = idx(2 * pair - 1); ib = idx(2 * pair)
        node = nnode + pair
        if (npair < 2 * nthr) then                      ! serial over merges: attempts report progress
          call prog_ctx(PUNIT * round + PUNIT * (pair - 1) / npair, ptotal, round, nrounds, pair, npair, &
                        int(cl(ia)%n + cl(ib)%n, i8))
        end if
        ms = fmix32(ieor(fmix32(s32 + 1013904223_i8), fmix32(int(round, i8) * 65536_i8 + pair)))
        if (ms == 0) ms = 7
        call rng_seed(mrng, ms)
        call merge_clusters(cl(ia), cl(ib), df, kf, mrng, att0, ms, merged, gt, gu, outcome, natt, rlev)
        first = ia
        if (merged%node == -1) first = ib            ! B was larger and became A
        tree(:, node) = [real(node, dp), 0.0_dp, real(merged%n, dp), real(cl(first)%node, dp), &
                         real(cl(merge(ib, ia, first == ia))%node, dp), real(round, dp), &
                         sqrt(merged%rg2), gt, gu, real(outcome, dp), real(natt, dp), real(rlev, dp)]
        deallocate(cl(ia)%pos, cl(ib)%pos)
        cl(ia)%n = 0; cl(ib)%n = 0
        call move_alloc(merged%pos, cl(node)%pos)
        cl(node)%n = merged%n; cl(node)%rg2 = merged%rg2; cl(node)%rmax = merged%rmax
        if (allocated(merged%rad)) then
          call move_alloc(merged%rad, cl(node)%rad)
          cl(node)%mass = merged%mass; cl(node)%rmaxr = merged%rmaxr; cl(node)%mref = merged%mref
        end if
        cl(node)%node = node
        nxt(pair) = node
        !$omp atomic capture
        npdone = npdone + 1
        mine = npdone
        !$omp end atomic
        if (every > 0 .and. (mod(mine, max(1, npair / 100)) == 0 .or. mine == npair .or. npair < 2 * nthr)) then
          write(ptxt, '(a,i0,a,i0,a,i0,a,i0)') 'round ', round, ' / ', nrounds, ' · merges ', mine, ' / ', npair
          call prog_report(PUNIT * round + PUNIT * mine / npair, ptotal, trim(ptxt))
        end if
      end do
      !$omp end parallel do
      call prog_ctx_clear()
      do pair = 1, npair
        node = nnode + pair
        res%nmerge = res%nmerge + 1
        if (int(tree(10, node)) == 0) res%nexactmerge = res%nexactmerge + 1
        if (int(tree(10, node)) == 2) res%nballistic = res%nballistic + 1
      end do
      nnode = nnode + npair
      pair = npair
      if (mod(nact, 2) == 1) then
        pair = pair + 1
        nxt(pair) = idx(nact)
      end if
      nact = pair
      idx(1:nact) = nxt(1:nact)
    end do

    ! Root: positions. Adaptive: drop dissolved nodes and renumber. Then start indices
    ! from the root down (children were created before their parents).
    call move_alloc(cl(idx(1))%pos, res%pos)
    if (allocated(cl(idx(1))%rad)) call move_alloc(cl(idx(1))%rad, res%rad)
    res%rg = sqrt(cl(idx(1))%rg2)
    if (adapt) call compact_tree(tree, nnode)
    call set_starts(tree, nnode)
    res%tree = tree(:, 1:nnode)
    res%nnode = nnode
    call fit_hierarchy(res)

  contains

    ! A := A + B with exact merges only. If the exact Gamma cannot be met, B is
    ! decomposed along its own merge tree (larger child first); a leaf (particle-cluster
    ! subcluster) is replaced by single monomers added to A with particle-cluster steps.
    ! A work list instead of recursion: decompositions can be thousands deep.
    ! Entries > 0: a cluster (node id) to merge; < 0: grow A by -entry single monomers.
    subroutine absorb(ia, ib0)
      integer, intent(inout) :: ia
      integer, intent(in) :: ib0
      integer, allocatable :: work(:), tmpw(:)
      type(cluster_t) :: merged
      type(rng_t) :: mrng2
      integer(i8) :: ms2
      real(dp) :: gt, gu
      integer :: nw, ib, outcome, natt, rlev, first, node, c1, c2, n1, pending
      allocate(work(64)); nw = 1; work(1) = ib0
      pending = 0                  ! single monomers to add before the next cluster merge
      do while (nw > 0)
        ib = work(nw); nw = nw - 1
        kpiece = kpiece + 1
        ms2 = fmix32(ieor(base, fmix32(int(kpiece, i8) * 40503_i8)))
        if (ms2 == 0) ms2 = 7
        if (ib < 0) then
          pending = pending + (-ib)
          cycle
        end if
        if (pending > 0) then      ! consecutive monomer additions in one step (A loaded once)
          call grow_by_monomers(ia, pending, fmix32(ms2 + 977_i8))
          pending = 0
        end if
        call rng_seed(mrng2, ms2)
        call merge_clusters(cl(ia), cl(ib), df, kf, mrng2, att0, ms2, merged, gt, gu, outcome, natt, rlev, &
                            exact_only=.true.)
        if (outcome /= -9) then
          call ensure_cap(nnode + 1)
          nnode = nnode + 1; node = nnode
          first = ia
          if (merged%node == -1) first = ib
          tree(:, node) = [real(node, dp), 0.0_dp, real(merged%n, dp), real(cl(first)%node, dp), &
                           real(cl(merge(ib, ia, first == ia))%node, dp), real(round, dp), &
                           sqrt(merged%rg2), gt, gu, real(outcome, dp), real(natt, dp), real(rlev, dp)]
          deallocate(cl(ia)%pos, cl(ib)%pos)
          cl(ia)%n = 0; cl(ib)%n = 0
          call move_alloc(merged%pos, cl(node)%pos)
          cl(node)%n = merged%n; cl(node)%rg2 = merged%rg2; cl(node)%rmax = merged%rmax; cl(node)%node = node
          res%nmerge = res%nmerge + 1
          if (outcome == 0) res%nexactmerge = res%nexactmerge + 1
          ia = node
          cycle
        end if
        ! decompose B
        res%ndecomp = res%ndecomp + 1
        if (nw + 2 > size(work)) then
          allocate(tmpw(2 * size(work))); tmpw(1:nw) = work(1:nw); call move_alloc(tmpw, work)
        end if
        c1 = int(tree(4, ib)); c2 = int(tree(5, ib))
        if (c1 > 0) then
          n1 = int(tree(3, c1))
          if (c2 > 0) then
            call extract(ib, 1, n1, c1)
            call extract(ib, n1 + 1, cl(ib)%n, c2)
            nw = nw + 1; work(nw) = c2                 ! smaller child after ...
          else                                         ! B was grown by single monomers
            call extract(ib, 1, n1, c1)
            nw = nw + 1; work(nw) = -(cl(ib)%n - n1)   ! ... its monomers after its base
          end if
          nw = nw + 1; work(nw) = c1                   ! larger child first
          deallocate(cl(ib)%pos); cl(ib)%n = 0
          tree(10, ib) = -2.0_dp                       ! dissolved
        else                                           ! leaf: single monomers
          n1 = cl(ib)%n
          deallocate(cl(ib)%pos); cl(ib)%n = 0
          tree(10, ib) = -2.0_dp
          nw = nw + 1; work(nw) = -n1
        end if
      end do
      if (pending > 0) call grow_by_monomers(ia, pending, fmix32(base + int(kpiece, i8) + 977_i8))
    end subroutine absorb

    ! Grow the cluster and tree arrays (adaptive decomposition creates nodes on the way).
    subroutine ensure_cap(k)
      integer, intent(in) :: k
      type(cluster_t), allocatable :: c2(:)
      real(dp), allocatable :: t2(:, :)
      integer :: i, nc
      if (k <= size(cl)) return
      nc = max(2 * size(cl), k + 16)
      allocate(c2(nc))
      do i = 1, size(cl)
        c2(i)%n = cl(i)%n; c2(i)%rg2 = cl(i)%rg2; c2(i)%rmax = cl(i)%rmax; c2(i)%node = cl(i)%node
        if (allocated(cl(i)%pos)) call move_alloc(cl(i)%pos, c2(i)%pos)
      end do
      call move_alloc(c2, cl)
      allocate(t2(NTREECOL, nc)); t2 = 0
      t2(:, 1:size(tree, 2)) = tree
      call move_alloc(t2, tree)
    end subroutine ensure_cap

    ! Child cluster k = monomers lo..hi of cluster b (its sub-tree stays valid), centred.
    subroutine extract(b, lo, hi, k)
      integer, intent(in) :: b, lo, hi, k
      cl(k)%n = hi - lo + 1
      if (allocated(cl(k)%pos)) deallocate(cl(k)%pos)
      allocate(cl(k)%pos(3, cl(k)%n))
      cl(k)%pos = cl(b)%pos(:, lo:hi)
      call centre(cl(k))
      cl(k)%node = k
    end subroutine extract

    ! A grows by nadd single monomers (particle-cluster steps, each with the exact Gamma).
    subroutine grow_by_monomers(ia, nadd, sd)
      integer, intent(inout) :: ia
      integer, intent(in) :: nadd
      integer(i8), intent(in) :: sd
      type(pc_t) :: g
      integer :: na, node
      na = cl(ia)%n
      g = pc_t()        ! defined state before pc_init (newer gfortran warns otherwise; no effect)
      call pc_init(g, df, kf, sd, na + nadd, start=cl(ia)%pos(:, 1:na))
      call pc_extend(g, na + nadd)
      call ensure_cap(nnode + 1)
      nnode = nnode + 1; node = nnode
      deallocate(cl(ia)%pos); cl(ia)%n = 0
      cl(node)%n = na + nadd
      allocate(cl(node)%pos(3, na + nadd)); cl(node)%pos = g%pos(:, 1:na + nadd)
      res%ngrown = res%ngrown + nadd
      if (g%nexact < nadd) res%nballistic = res%nballistic + (nadd - g%nexact)   ! inexact PC placements
      call pc_free(g)
      call centre(cl(node))
      cl(node)%node = node
      ! child_b = 0: grown by monomers; outcome 3; "attempts" column = monomers added
      tree(:, node) = [real(node, dp), 0.0_dp, real(na + nadd, dp), real(ia, dp), 0.0_dp, real(round, dp), &
                       sqrt(cl(node)%rg2), 0.0_dp, 0.0_dp, 3.0_dp, real(nadd, dp), 0.0_dp]
      res%nmerge = res%nmerge + 1
      ia = node
    end subroutine grow_by_monomers

  end subroutine cca_generate


  ! ---------------------------------------------------------------- size-ratio variant
  ! Cluster-cluster with a size ratio x = N_B / N_A (0 < x <= 1) at every merge
  ! (experimental). A cluster of n monomers is built by splitting n into
  ! n_B = round(n x / (1 + x)) and n_A = n - n_B, building both the same way
  ! (recursively) and merging them with the exact Gamma; clusters of at most 2 ns
  ! monomers are grown with particle-cluster (leaves). x = 1: balanced hierarchy;
  ! x -> 0: accretion of small clusters (towards particle-cluster).
  ! Tree: as cca_generate; the "round" column holds the height of the node
  ! (leaves 0), so hierarchy levels keep their meaning. Random streams: leaf k in
  ! creation order uses seed + 7919 k, merge j a stream derived from (seed, j).
  recursive subroutine ratio_split_count(n, x, ns, nleaf, nbmin)
    integer, intent(in) :: n, ns, nbmin
    real(dp), intent(in) :: x
    integer, intent(inout) :: nleaf
    integer :: nb, s
    s = n
    do while (s > 2 * ns)
      nb = max(1, nint(real(s, dp) * x / (1.0_dp + x)))
      nb = min(nb, s / 2)
      if (nb < nbmin) exit
      call ratio_split_count(nb, x, ns, nleaf, nbmin)
      s = s - nb
    end do
    nleaf = nleaf + 1
  end subroutine ratio_split_count

  ! strict: every merge must meet the exact Gamma; the build stops at the first failure
  ! and returns failed = .true. (used by the search for the largest working x).
  subroutine cca_generate_ratio(n, df, kf, seed, ns_in, x, res, progress, attempts, strict, failed, radii)
    use, intrinsic :: iso_fortran_env, only: output_unit
    integer, intent(in) :: n, ns_in
    real(dp), intent(in) :: df, kf, x
    integer(i8), intent(in) :: seed
    type(cca_result_t), intent(out) :: res
    integer, intent(in), optional :: progress, attempts
    logical, intent(in), optional :: strict
    logical, intent(out), optional :: failed
    real(dp), intent(in), optional :: radii(:)     ! polydisperse: radii of all n particles
    logical :: strict_, bad, poly
    real(dp) :: mref
    integer :: nbmin
    type(cluster_t), allocatable :: cl(:)
    real(dp), allocatable :: tree(:, :)
    integer :: ns, nleaf, nnode, kmerge, every, att0, root, k, ia, ib, nmerge_total
    integer(i8) :: s32
    integer(i8), parameter :: PUNIT = 1000
    every = 0
    if (present(progress)) every = progress
    att0 = 0
    if (present(attempts)) att0 = attempts
    strict_ = .false.
    if (present(strict)) strict_ = strict
    bad = .false.
    if (present(failed)) failed = .false.
    s32 = iand(seed, 4294967295_i8)
    ns = ns_in
    if (ns <= 0) ns = cca_subcluster_size(n)
    ns = max(2, ns)
    nleaf = 0
    nbmin = 1
    if (present(radii)) nbmin = ratio_nbmin_poly
    call ratio_split_count(n, x, ns, nleaf, nbmin)
    nmerge_total = nleaf - 1
    nnode = 2 * nleaf - 1
    allocate(cl(nnode), tree(NTREECOL, nnode)); tree = 0
    kmerge = 0
    res%n = n; res%ns = ns; res%nsub = nleaf
    poly = present(radii)
    mref = 1.0_dp
    if (poly) mref = sum(radii(1:n) ** 3) / real(n, dp)
    call prog_on(every > 0)
    call build(n, 1, 0, root)
    if (bad) then
      if (present(failed)) failed = .true.
      return
    end if
    call move_alloc(cl(root)%pos, res%pos)
    if (allocated(cl(root)%rad)) call move_alloc(cl(root)%rad, res%rad)
    res%rg = sqrt(cl(root)%rg2)
    ! start indices from the root down (children were created before their parent)
    tree(2, root) = 1.0_dp
    do k = nnode, 1, -1
      if (tree(4, k) > 0) then
        ia = int(tree(4, k)); ib = int(tree(5, k))
        tree(2, ia) = tree(2, k)
        tree(2, ib) = tree(2, k) + tree(3, ia)
      end if
    end do
    call move_alloc(tree, res%tree)
    res%nnode = nnode
    call fit_hierarchy(res)
  contains
    ! The chain of A clusters is walked in a loop (it can be thousands of merges long for
    ! small x); the B pieces are built recursively (nesting ~ log N).
    ! Node ids are laid out in advance (leaf, then for each piece its sub-tree and the merge
    ! node), and seeds derive from node ids, so the pieces of a chain can be built in
    ! parallel (OpenMP tasks, outermost chain) with results independent of the threads.
    ! Polydisperse: the particles of this sub-tree are radii(off0+1 : off0+m), laid out like the
    ! node ids (leaf first, then each piece), so the result keeps the order of radii.
    recursive subroutine build(m, id0, off0, node)
      integer, intent(in) :: m, id0, off0
      integer, intent(out) :: node
      integer, allocatable :: bsizes(:), tmp(:), bstart(:), broot(:), mid(:), boff(:)
      integer :: nb, s, nchain, j, a_node, b_node, i, outcome, natt, rlev, cur, nl, km
      logical :: outer
      type(cluster_t) :: ch                       ! the growing A of this chain (fixed frame)
      type(grid_t) :: gridA
      type(rng_t) :: mrng
      integer(i8) :: ms
      real(dp) :: sums(4), gt, gu
      character(len=120) :: txt
      node = id0
      if (is_bad()) return                        ! another piece failed (strict trial): stop
      allocate(bsizes(64)); nchain = 0; s = m
      do while (s > 2 * ns)
        nb = max(1, nint(real(s, dp) * x / (1.0_dp + x)))
        nb = min(nb, s / 2)
        if (nb < nbmin) exit                     ! polydisperse: no tiny pieces (see ratio_nbmin_poly)
        if (nchain == size(bsizes)) then
          allocate(tmp(2 * nchain)); tmp(1:nchain) = bsizes; call move_alloc(tmp, bsizes)
        end if
        nchain = nchain + 1; bsizes(nchain) = nb
        s = s - nb
      end do
      call make_leaf(s, id0, off0)
      node = id0
      if (nchain == 0) return
      allocate(bstart(nchain), broot(nchain), mid(nchain), boff(nchain))
      cur = id0 + 1
      do j = nchain, 1, -1
        nl = 0
        call ratio_split_count(bsizes(j), x, ns, nl, nbmin)
        bstart(j) = cur; cur = cur + 2 * nl - 1
        mid(j) = cur; cur = cur + 1
      end do
      boff(nchain) = off0 + s
      do j = nchain - 1, 1, -1
        boff(j) = boff(j + 1) + bsizes(j + 1)
      end do
      ! all pieces of the chain: in parallel at the outermost level (inside it is inactive)
      outer = .true.
      !$ outer = .not. omp_in_parallel()
      ! largest pieces first: they take longest and are the most likely to fail a strict trial
      !$omp parallel if (outer .and. nchain > 1)
      !$omp single
      do j = 1, nchain
        !$omp task firstprivate(j) shared(bsizes, bstart, broot, boff)
        call build(bsizes(j), bstart(j), boff(j), broot(j))
        !$omp end task
      end do
      !$omp end single
      !$omp end parallel
      if (is_bad()) return
      ! chain: A in a fixed frame (the leaf's centred frame) with room for all m monomers
      a_node = id0
      ch%n = s
      allocate(ch%pos(3, m)); ch%pos(:, 1:s) = cl(a_node)%pos(:, 1:s)
      ch%off = 0.0_dp; ch%rg2 = cl(a_node)%rg2; ch%rmax = cl(a_node)%rmax
      deallocate(cl(a_node)%pos)
      call grid_init(gridA, GRID_CELL, m)
      sums = 0.0_dp
      if (poly) then
        allocate(ch%rad(m)); ch%rad(1:s) = cl(a_node)%rad(1:s); deallocate(cl(a_node)%rad)
        ch%mass = cl(a_node)%mass; ch%rmaxr = cl(a_node)%rmaxr; ch%mref = mref
        do i = 1, s
          call grid_insert_r(gridA, i, ch%pos(1, i), ch%pos(2, i), ch%pos(3, i), ch%rad(i))
          sums(1:3) = sums(1:3) + ch%rad(i) ** 3 * ch%pos(:, i)
          sums(4) = sums(4) + ch%rad(i) ** 3 * (ch%pos(1, i) ** 2 + ch%pos(2, i) ** 2 + ch%pos(3, i) ** 2)
        end do
      else
        do i = 1, s
          call grid_insert(gridA, i, ch%pos(1, i), ch%pos(2, i), ch%pos(3, i))
          sums(1:3) = sums(1:3) + ch%pos(:, i)
          sums(4) = sums(4) + ch%pos(1, i) ** 2 + ch%pos(2, i) ** 2 + ch%pos(3, i) ** 2
        end do
      end if
      do j = nchain, 1, -1
        if (is_bad()) exit
        b_node = broot(j)
        ms = fmix32(ieor(fmix32(s32 + 1013904223_i8), fmix32(int(mid(j), i8) * 2654435761_i8)))
        if (ms == 0) ms = 7
        call rng_seed(mrng, ms)
        !$omp atomic capture
        kmerge = kmerge + 1
        km = kmerge
        !$omp end atomic
        if (outer) call prog_ctx(PUNIT * km / max(1, nmerge_total), PUNIT, km, nmerge_total, 1, 1, &
                                 int(ch%n + cl(b_node)%n, i8))
        call merge_chain(ch, cl(b_node), gridA, sums, df, kf, mrng, att0, ms, gt, gu, outcome, natt, rlev, strict_)
        if (outer) call prog_ctx_clear()
        if (outcome == -9) then
          !$omp atomic write
          bad = .true.
          exit
        end if
        tree(:, mid(j)) = [real(mid(j), dp), 0.0_dp, real(ch%n, dp), real(a_node, dp), real(b_node, dp), &
                           real(1 + max(int(tree(6, a_node)), int(tree(6, b_node))), dp), sqrt(ch%rg2), gt, gu, &
                           real(outcome, dp), real(natt, dp), real(rlev, dp)]
        a_node = mid(j)
        !$omp atomic
        res%nmerge = res%nmerge + 1
        if (outcome == 0) then
          !$omp atomic
          res%nexactmerge = res%nexactmerge + 1
        end if
        if (outcome == 2) then
          !$omp atomic
          res%nballistic = res%nballistic + 1
        end if
        deallocate(cl(b_node)%pos); cl(b_node)%n = 0
        if (allocated(cl(b_node)%rad)) deallocate(cl(b_node)%rad)
        if (every > 0 .and. (mod(km, max(1, nmerge_total / 200)) == 0 .or. km == nmerge_total)) then
          write(txt, '(a,i0,a,i0,a,i0,a)') 'merges ', km, ' / ', nmerge_total, ' (', ch%n, ' monomers)'
          call prog_report(PUNIT * km / max(1, nmerge_total), PUNIT, trim(txt))
        end if
      end do
      call grid_free(gridA)
      node = a_node
      if (is_bad()) return
      ! the finished chain as an ordinary centred cluster
      cl(node)%n = ch%n
      allocate(cl(node)%pos(3, ch%n))
      cl(node)%pos = ch%pos(:, 1:ch%n)
      if (poly) then
        allocate(cl(node)%rad(ch%n)); cl(node)%rad = ch%rad(1:ch%n); cl(node)%mref = mref
      end if
      call centre(cl(node))
      cl(node)%node = node
    end subroutine build

    logical function is_bad()
      !$omp atomic read
      is_bad = bad
    end function is_bad

    subroutine make_leaf(m, node, off)
      integer, intent(in) :: m, node, off
      type(pc_t) :: g
      g = pc_t()
      if (poly) then
        call pc_init(g, df, kf, s32 + 7919_i8 * node, m, radii=radii(off + 1:off + m))
      else
        call pc_init(g, df, kf, s32 + 7919_i8 * node, m)
      end if
      call pc_extend(g, m)
      cl(node)%n = m
      allocate(cl(node)%pos(3, m)); cl(node)%pos = g%pos(:, 1:m)
      if (poly) then
        allocate(cl(node)%rad(m)); cl(node)%rad = g%rad(1:m); cl(node)%mref = mref
      end if
      call pc_free(g)
      call centre(cl(node))
      cl(node)%node = node
      tree(:, node) = [real(node, dp), 0.0_dp, real(m, dp), 0.0_dp, 0.0_dp, 0.0_dp, sqrt(cl(node)%rg2), &
                       0.0_dp, 0.0_dp, -1.0_dp, 0.0_dp, -1.0_dp]
    end subroutine make_leaf

  end subroutine cca_generate_ratio

  ! Remove dissolved nodes (outcome -2) and renumber ids and children.
  subroutine compact_tree(tree, nnode)
    real(dp), intent(inout) :: tree(:, :)
    integer, intent(inout) :: nnode
    integer, allocatable :: newid(:)
    integer :: k, j
    allocate(newid(0:nnode)); newid = 0
    j = 0
    do k = 1, nnode
      if (int(tree(10, k)) /= -2) then
        j = j + 1; newid(k) = j
      end if
    end do
    j = 0
    do k = 1, nnode
      if (newid(k) == 0) cycle
      j = j + 1
      tree(:, j) = tree(:, k)
      tree(1, j) = real(j, dp)
      tree(4, j) = real(newid(int(tree(4, j))), dp)
      tree(5, j) = real(newid(int(tree(5, j))), dp)
    end do
    nnode = j
  end subroutine compact_tree

  ! Start index of every node from the root (last row) down; child_b = 0: grown by monomers.
  subroutine set_starts(tree, nnode)
    real(dp), intent(inout) :: tree(:, :)
    integer, intent(in) :: nnode
    integer :: k, ia, ib
    tree(2, nnode) = 1.0_dp
    do k = nnode, 1, -1
      ia = int(tree(4, k)); ib = int(tree(5, k))
      if (ia > 0) tree(2, ia) = tree(2, k)
      if (ib > 0) tree(2, ib) = tree(2, k) + tree(3, ia)
    end do
  end subroutine set_starts

  ! Fitted Df, kf: regression of log N on log Rg over all tree nodes with N >= 8.
  subroutine fit_hierarchy(res)
    type(cca_result_t), intent(inout) :: res
    real(dp) :: sx, sy, sxx, sxy, xx, yy, slope
    integer :: k, cnt
    sx = 0; sy = 0; sxx = 0; sxy = 0; cnt = 0
    do k = 1, res%nnode
      if (res%tree(3, k) >= 8.0_dp .and. res%tree(7, k) > 0.0_dp) then
        xx = log(res%tree(7, k)); yy = log(res%tree(3, k))
        sx = sx + xx; sy = sy + yy; sxx = sxx + xx * xx; sxy = sxy + xx * yy; cnt = cnt + 1
      end if
    end do
    res%fitok = cnt >= 3
    if (.not. res%fitok) return
    slope = (cnt * sxy - sx * sy) / (cnt * sxx - sx * sx)
    res%dffit = slope
    res%kffit = exp((sy - slope * sx) / cnt)
  end subroutine fit_hierarchy

end module ff_cca
