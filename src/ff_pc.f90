! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Tunable particle-cluster aggregation, monodisperse (a = 1).
! Filippov, Zurita & Rosner (2000), J. Colloid Interface Sci. 229, 261.
!
! Each new monomer is placed at the distance Gamma from the current centre of mass that makes
! N = kf (Rg/a)^Df hold exactly after the step, touching at least one monomer
! and overlapping none.
!
! Candidates are monomers whose contact sphere (radius 2) meets the sphere of
! radius Gamma around the centre of mass. Up to 64 of them are tried, in random
! order without repetition, 8 random points on the intersection circle each.
!
! Finding candidates: monomers are binned by their distance d0 from a reference
! point c0 (the centre of mass at the last rebuild of the bins). With
! delta = |CoM - c0|, every candidate lies in the bins covering
! [Gamma - 2 - delta, Gamma + 2 + delta] (the "band"). The bins are rebuilt when
! the work caused by the drift has added up to the cost of a rebuild.
!
! Two ways to choose candidates from the band:
!  - exact: list all candidates, sort them by index, and pick in random order;
!    the cost per step is the number of candidates, ~ N^(2/3) for compact
!    aggregates.
!  - sampling (for large bands): draw band members uniformly at random and keep
!    those that are candidates and not yet tried. This picks candidates uniformly
!    without repetition, the same distribution as the exact procedure, at a cost
!    independent of N.
! The exact procedure is used whenever the band holds at most EXACT_BAND
! monomers (e.g. in all cluster-cluster subclusters), sampling beyond.
module ff_pc
  use ff_kinds, only: dp, i8, PI, CONTACT, CONTACT2
  use ff_rng, only: rng_t, rng_seed, rng_next
  use ff_grid, only: grid_t, grid_init, grid_insert, grid_overlaps_mono, grid_free, GRID_CELL, &
                     grid_insert_r, grid_overlaps_r
  use ff_jkr, only: jkr_ceq, jkr_cd, jkr_cd2
  use ff_fdlibm, only: fd_sin, fd_cos, fd_pow
  implicit none
  private
  public :: pc_t, pc_init, pc_extend, pc_rg2, pc_fit_df, pc_free, pc_moments, EXACT_BAND
  ! Groups (experimental): the law is enforced after every `group` monomers; the others get
  ! target distances that scatter around the required one (squared distance times
  ! 1 + spread (2u - 1), u uniform), so new monomers can also go inside. group = 1: classic.
  integer, public :: pc_default_group = 1
  real(dp), public :: pc_default_spread = 0.0_dp

  real(dp), parameter :: BIN_W = 2.0_dp       ! radial bin width
  integer, parameter :: EXACT_BAND = 1024     ! bands up to this size use the exact procedure
  integer, parameter :: MAX_CAND = 64         ! candidates tried per step
  integer, parameter :: MAX_DRAWS = 4096      ! sampling draws per step before switching to exact

  type :: pc_t
    real(dp) :: df = 1.8_dp, kf = 1.3_dp
    integer :: group = 1, target = 0
    real(dp) :: spread = 0.0_dp
    type(rng_t) :: rng = rng_t()
    integer :: n = 0, cap = 0
    integer :: nexact = 0                         ! placements that hit Gamma exactly
    real(dp), allocatable :: pos(:, :)            ! (3, cap)
    ! prefix sums over the first k monomers: x y z xx yy zz xy xz yz (polydisperse: mass-weighted)
    real(dp), allocatable :: cs(:, :)             ! (9, 0:cap)
    ! Polydisperse (radii given to pc_init): rad(k) = radius of monomer k (fixed in advance, in
    ! growth order), mass ~ rad^3, ms(k) = mass of the first k monomers; the law is in count
    ! form with the mass-weighted R_g of the centres (option C), lengths in units of r_p,geo.
    logical :: poly = .false.
    real(dp), allocatable :: rad(:), ms(:)
    real(dp) :: mref = 1.0_dp                     ! mass form: N_eff = mass / mref (mean mass of all cap)
    real(dp) :: rmaxr = 0.0_dp                    ! largest radius placed so far
    type(grid_t) :: grid = grid_t()
    ! radial bins: bin b holds pool(bstart(b) : bstart(b)+bcnt(b)-1), capacity bcap(b)
    real(dp) :: c0(3) = 0.0_dp
    integer :: nbins = 0, ptop = 0
    integer, allocatable :: bstart(:), bcnt(:), bcap(:), pool(:)
    integer(i8) :: waste = 0                      ! drift-caused work since the last rebuild
    integer, allocatable :: cand(:), work(:)
    integer :: tried(MAX_CAND) = 0
    ! diagnostics
    integer :: nrebuild = 0
    integer(i8) :: nvisit = 0, ncandsum = 0, ndraws = 0, nexactpath = 0, nsampled = 0
  end type pc_t

contains

  ! cap: final number of monomers (arrays are sized once).
  ! start: optional monomers to begin with (default: one monomer at the origin);
  ! used to grow an existing cluster further by single monomers.
  subroutine pc_init(g, df, kf, seed, cap, start, radii, mref)
    type(pc_t), intent(out) :: g
    real(dp), intent(in) :: df, kf
    integer(i8), intent(in) :: seed
    integer, intent(in) :: cap
    real(dp), intent(in), optional :: start(:, :)
    real(dp), intent(in), optional :: radii(:)     ! polydisperse: radius of every monomer (>= cap)
    real(dp), intent(in), optional :: mref         ! polydisperse: mean particle mass of the whole
                                                   ! aggregate (default: mean over these radii)
    integer(i8) :: s
    integer :: i
    g%df = df; g%kf = kf
    g%group = pc_default_group; g%spread = pc_default_spread
    s = iand(seed, 4294967295_i8)
    if (s == 0) s = 1                              ! zero seed -> 1
    call rng_seed(g%rng, s)
    g%cap = max(cap, 1)
    allocate(g%pos(3, g%cap), g%cs(9, 0:g%cap), g%cand(g%cap), g%work(g%cap))
    g%cs(:, 0) = 0.0_dp
    if (present(radii)) then
      g%poly = .true.
      allocate(g%rad(g%cap), g%ms(0:g%cap))
      g%rad = radii(1:g%cap); g%ms(0) = 0.0_dp
      g%mref = sum(g%rad ** 3) / real(g%cap, dp)
      if (present(mref)) g%mref = mref
    end if
    call grid_init(g%grid, GRID_CELL, g%cap)
    g%nbins = 64
    allocate(g%bstart(g%nbins), g%bcnt(g%nbins), g%bcap(g%nbins), g%pool(1024))
    g%bstart = 1; g%bcnt = 0; g%bcap = 0; g%ptop = 0
    g%c0 = 0.0_dp
    g%n = 0; g%nexact = 0
    if (present(start)) then
      do i = 1, size(start, 2)
        call add(g, start(1, i), start(2, i), start(3, i))
      end do
    else
      call add(g, 0.0_dp, 0.0_dp, 0.0_dp)
    end if
  end subroutine pc_init

  subroutine pc_free(g)
    type(pc_t), intent(inout) :: g
    if (allocated(g%pos)) deallocate(g%pos, g%cs, g%cand, g%work, g%bstart, g%bcnt, g%bcap, g%pool)
    if (allocated(g%rad)) deallocate(g%rad, g%ms)
    call grid_free(g%grid)
    g%n = 0
  end subroutine pc_free

  integer function bin_of(g, i)
    type(pc_t), intent(in) :: g
    integer, intent(in) :: i
    real(dp) :: dx, dy, dz
    dx = g%pos(1, i) - g%c0(1); dy = g%pos(2, i) - g%c0(2); dz = g%pos(3, i) - g%c0(3)
    bin_of = int(sqrt(dx * dx + dy * dy + dz * dz) / BIN_W) + 1
  end function bin_of

  subroutine grow_bins(g, b)
    type(pc_t), intent(inout) :: g
    integer, intent(in) :: b
    integer :: nb
    integer, allocatable :: t1(:), t2(:), t3(:)
    if (b <= g%nbins) return
    nb = max(2 * g%nbins, b + 16)
    allocate(t1(nb), t2(nb), t3(nb))
    t1 = 1; t2 = 0; t3 = 0
    t1(1:g%nbins) = g%bstart; t2(1:g%nbins) = g%bcnt; t3(1:g%nbins) = g%bcap
    call move_alloc(t1, g%bstart); call move_alloc(t2, g%bcnt); call move_alloc(t3, g%bcap)
    g%nbins = nb
  end subroutine grow_bins

  subroutine pool_reserve(g, m)
    type(pc_t), intent(inout) :: g
    integer, intent(in) :: m
    integer, allocatable :: t(:)
    if (m <= size(g%pool)) return
    allocate(t(max(m, 2 * size(g%pool))))
    t(1:g%ptop) = g%pool(1:g%ptop)
    call move_alloc(t, g%pool)
  end subroutine pool_reserve

  ! Append monomer i to its bin; a full bin moves to the end of the pool with
  ! twice the capacity (the old space is reclaimed at the next rebuild).
  subroutine bin_insert(g, i)
    type(pc_t), intent(inout) :: g
    integer, intent(in) :: i
    integer :: b, nc
    b = bin_of(g, i)
    call grow_bins(g, b)
    if (g%bcnt(b) == g%bcap(b)) then
      nc = max(8, 2 * g%bcap(b))
      call pool_reserve(g, g%ptop + nc)
      if (g%bcnt(b) > 0) g%pool(g%ptop + 1:g%ptop + g%bcnt(b)) = g%pool(g%bstart(b):g%bstart(b) + g%bcnt(b) - 1)
      g%bstart(b) = g%ptop + 1
      g%bcap(b) = nc
      g%ptop = g%ptop + nc
    end if
    g%pool(g%bstart(b) + g%bcnt(b)) = i
    g%bcnt(b) = g%bcnt(b) + 1
  end subroutine bin_insert

  ! New reference point; bins laid out contiguously with some room to grow.
  subroutine bins_rebuild(g, cx, cy, cz)
    type(pc_t), intent(inout) :: g
    real(dp), intent(in) :: cx, cy, cz
    integer :: i, b, s, bmax
    g%c0 = [cx, cy, cz]
    bmax = 1
    do i = 1, g%n
      g%work(i) = bin_of(g, i)
      bmax = max(bmax, g%work(i))
    end do
    call grow_bins(g, bmax)
    g%bcnt = 0
    do i = 1, g%n
      g%bcnt(g%work(i)) = g%bcnt(g%work(i)) + 1
    end do
    s = 0
    do b = 1, g%nbins
      g%bstart(b) = s + 1
      if (g%bcnt(b) > 0) then
        g%bcap(b) = g%bcnt(b) + g%bcnt(b) / 2 + 4
      else
        g%bcap(b) = 0
      end if
      s = s + g%bcap(b)
    end do
    g%ptop = s
    call pool_reserve(g, s)
    g%bcnt = 0
    do i = 1, g%n
      b = g%work(i)
      g%pool(g%bstart(b) + g%bcnt(b)) = i
      g%bcnt(b) = g%bcnt(b) + 1
    end do
    g%nrebuild = g%nrebuild + 1
    g%waste = 0
  end subroutine bins_rebuild

  subroutine add(g, x, y, z)
    type(pc_t), intent(inout) :: g
    real(dp), intent(in) :: x, y, z
    integer :: i, k
    if (g%n >= g%cap) error stop 'ff_pc: capacity exceeded'
    k = g%n + 1; i = g%n
    g%pos(1, k) = x; g%pos(2, k) = y; g%pos(3, k) = z
    if (g%poly) then
      call add_poly(g, k, x, y, z)
      return
    end if
    g%cs(1, k) = g%cs(1, i) + x
    g%cs(2, k) = g%cs(2, i) + y
    g%cs(3, k) = g%cs(3, i) + z
    g%cs(4, k) = g%cs(4, i) + x * x
    g%cs(5, k) = g%cs(5, i) + y * y
    g%cs(6, k) = g%cs(6, i) + z * z
    g%cs(7, k) = g%cs(7, i) + x * y
    g%cs(8, k) = g%cs(8, i) + x * z
    g%cs(9, k) = g%cs(9, i) + y * z
    call grid_insert(g%grid, k, x, y, z)
    g%n = k
    call bin_insert(g, k)
  end subroutine add

  subroutine add_poly(g, k, x, y, z)
    type(pc_t), intent(inout) :: g
    integer, intent(in) :: k
    real(dp), intent(in) :: x, y, z
    real(dp) :: m
    integer :: i
    i = k - 1
    m = g%rad(k) ** 3
    g%ms(k) = g%ms(i) + m
    g%cs(1, k) = g%cs(1, i) + m * x
    g%cs(2, k) = g%cs(2, i) + m * y
    g%cs(3, k) = g%cs(3, i) + m * z
    g%cs(4, k) = g%cs(4, i) + m * x * x
    g%cs(5, k) = g%cs(5, i) + m * y * y
    g%cs(6, k) = g%cs(6, i) + m * z * z
    g%cs(7, k) = g%cs(7, i) + m * x * y
    g%cs(8, k) = g%cs(8, i) + m * x * z
    g%cs(9, k) = g%cs(9, i) + m * y * z
    call grid_insert_r(g%grid, k, x, y, z, g%rad(k))
    g%rmaxr = max(g%rmaxr, g%rad(k))
    g%n = k
    call bin_insert(g, k)
  end subroutine add_poly

  ! Squared radius of gyration of the first k monomers.
  pure function pc_rg2(g, k) result(r)
    type(pc_t), intent(in) :: g
    integer, intent(in) :: k
    real(dp) :: r, rk, mx, my, mz
    rk = real(k, dp)
    if (g%poly) rk = g%ms(k)
    mx = g%cs(1, k) / rk; my = g%cs(2, k) / rk; mz = g%cs(3, k) / rk
    r = max(0.0_dp, (g%cs(4, k) + g%cs(5, k) + g%cs(6, k)) / rk - (mx * mx + my * my + mz * mz))
  end function pc_rg2

  ! Centre of mass and covariance (gyration tensor) of the first k monomers.
  pure subroutine pc_moments(g, k, c, cov)
    type(pc_t), intent(in) :: g
    integer, intent(in) :: k
    real(dp), intent(out) :: c(3), cov(3, 3)
    real(dp) :: rk
    rk = real(k, dp)
    if (g%poly) rk = g%ms(k)
    c = g%cs(1:3, k) / rk
    cov(1, 1) = g%cs(4, k) / rk - c(1) * c(1)
    cov(2, 2) = g%cs(5, k) / rk - c(2) * c(2)
    cov(3, 3) = g%cs(6, k) / rk - c(3) * c(3)
    cov(1, 2) = g%cs(7, k) / rk - c(1) * c(2); cov(2, 1) = cov(1, 2)
    cov(1, 3) = g%cs(8, k) / rk - c(1) * c(3); cov(3, 1) = cov(1, 3)
    cov(2, 3) = g%cs(9, k) / rk - c(2) * c(3); cov(3, 2) = cov(2, 3)
  end subroutine pc_moments

  logical function free_at(g, x, y, z)
    type(pc_t), intent(in) :: g
    real(dp), intent(in) :: x, y, z
    if (g%poly) then
      free_at = .not. grid_overlaps_r(g%grid, g%pos, g%rad, x, y, z, g%rad(g%n + 1))
    else
      free_at = .not. grid_overlaps_mono(g%grid, g%pos, x, y, z)
    end if
  end function free_at

  ! Contact distance between monomer i and the next monomer (the JKR
  ! equilibrium distance when --jkr-d0 is set; ff_jkr).
  real(dp) function cdist(g, i)
    type(pc_t), intent(in) :: g
    integer, intent(in) :: i
    if (g%poly) then
      cdist = jkr_ceq(g%rad(i), g%rad(g%n + 1))
    else
      cdist = jkr_cd
    end if
  end function cdist

  ! Candidate condition: contact sphere of monomer i meets the Gamma sphere.
  logical function is_cand(g, i, mx, my, mz, gam)
    type(pc_t), intent(in) :: g
    integer, intent(in) :: i
    real(dp), intent(in) :: mx, my, mz, gam
    real(dp) :: dx, dy, dz, d
    dx = g%pos(1, i) - mx; dy = g%pos(2, i) - my; dz = g%pos(3, i) - mz
    d = sqrt(dx * dx + dy * dy + dz * dz)
    if (g%poly) then
      is_cand = d > 1.0e-9_dp .and. abs(d - gam) < cdist(g, i) - 1.0e-9_dp .and. d + gam > cdist(g, i) + 1.0e-9_dp
    else
      is_cand = d > 1.0e-9_dp .and. abs(d - gam) < jkr_cd - 1.0e-9_dp .and. d + gam > jkr_cd + 1.0e-9_dp
    end if
  end function is_cand

  ! Try 8 random points on the circle where the contact sphere of candidate i meets
  ! the Gamma sphere. True if placed.
  logical function try_candidate(g, i, mx, my, mz, g2) result(placed)
    type(pc_t), intent(inout) :: g
    integer, intent(in) :: i
    real(dp), intent(in) :: mx, my, mz, g2
    real(dp) :: ux, uy, uz, dd, x, rho2, rho, ax, ay, az, vx, vy, vz, vl, wx, wy, wz
    real(dp) :: qx, qy, qz, th, c, sn, px, py, pz
    integer :: tries
    placed = .false.
    ux = g%pos(1, i) - mx; uy = g%pos(2, i) - my; uz = g%pos(3, i) - mz
    dd = sqrt(ux * ux + uy * uy + uz * uz)
    ux = ux / dd; uy = uy / dd; uz = uz / dd
    if (g%poly) then
      x = (dd * dd + g2 - cdist(g, i) ** 2) / (2.0_dp * dd)
    else
      x = (dd * dd + g2 - jkr_cd2) / (2.0_dp * dd)
    end if
    rho2 = g2 - x * x
    if (rho2 < 0.0_dp) return
    rho = sqrt(rho2)
    ax = 1.0_dp; ay = 0.0_dp; az = 0.0_dp
    if (abs(ux) > 0.9_dp) then
      ax = 0.0_dp; ay = 1.0_dp
    end if
    vx = ay * uz - az * uy; vy = az * ux - ax * uz; vz = ax * uy - ay * ux
    vl = sqrt(vx * vx + vy * vy + vz * vz)
    vx = vx / vl; vy = vy / vl; vz = vz / vl
    wx = uy * vz - uz * vy; wy = uz * vx - ux * vz; wz = ux * vy - uy * vx
    qx = mx + ux * x; qy = my + uy * x; qz = mz + uz * x
    do tries = 1, 8
      th = (rng_next(g%rng) * 2.0_dp) * PI
      c = fd_cos(th); sn = fd_sin(th)
      px = qx + rho * (c * vx + sn * wx)
      py = qy + rho * (c * vy + sn * wy)
      pz = qz + rho * (c * vz + sn * wz)
      if (free_at(g, px, py, pz)) then
        call add(g, px, py, pz)
        g%nexact = g%nexact + 1
        placed = .true.
        return
      end if
    end do
  end function try_candidate

  ! Exact procedure: all candidates of bins b0..b1, sorted by index, up to 64
  ! tried in random order. True if placed.
  logical function exact_path(g, b0, b1, c0b, c1b, mx, my, mz, g2, gam) result(placed)
    type(pc_t), intent(inout) :: g
    integer, intent(in) :: b0, b1, c0b, c1b
    real(dp), intent(in) :: mx, my, mz, g2, gam
    integer :: b, m, i, nc, t, r
    g%nexactpath = g%nexactpath + 1
    nc = 0
    do b = b0, b1
      do m = g%bstart(b), g%bstart(b) + g%bcnt(b) - 1
        i = g%pool(m)
        if (is_cand(g, i, mx, my, mz, gam)) then
          nc = nc + 1; g%cand(nc) = i
        end if
      end do
      g%nvisit = g%nvisit + g%bcnt(b)
      if (b < c0b .or. b > c1b) g%waste = g%waste + g%bcnt(b)
    end do
    g%ncandsum = g%ncandsum + nc
    call isort(g%cand, nc, g%work)
    placed = .false.
    do t = 0, min(nc, MAX_CAND) - 1
      r = t + int(floor(rng_next(g%rng) * real(nc - t, dp)))
      i = g%cand(r + 1); g%cand(r + 1) = g%cand(t + 1); g%cand(t + 1) = i
      if (try_candidate(g, i, mx, my, mz, g2)) then
        placed = .true.; return
      end if
    end do
  end function exact_path

  ! Sampling: uniform draws from the band, keeping candidates not tried before.
  ! status: 1 = placed, 0 = 64 candidates tried without success,
  !         -1 = draw budget exhausted (caller falls back to the exact procedure).
  integer function sample_path(g, b0, c0b, c1b, ntot, mx, my, mz, g2, gam) result(status)
    type(pc_t), intent(inout) :: g
    integer, intent(in) :: b0, c0b, c1b, ntot
    real(dp), intent(in) :: mx, my, mz, g2, gam
    integer :: ntried, draws, u, b, i, k
    logical :: seen
    g%nsampled = g%nsampled + 1
    ntried = 0
    do draws = 1, MAX_DRAWS
      g%ndraws = g%ndraws + 1
      u = int(floor(rng_next(g%rng) * real(ntot, dp)))
      b = b0
      do while (u >= g%bcnt(b))
        u = u - g%bcnt(b); b = b + 1
      end do
      i = g%pool(g%bstart(b) + u)
      if (.not. is_cand(g, i, mx, my, mz, gam)) then
        if (b < c0b .or. b > c1b) g%waste = g%waste + 1
        cycle
      end if
      seen = .false.
      do k = 1, ntried
        if (g%tried(k) == i) then
          seen = .true.; exit
        end if
      end do
      if (seen) cycle
      ntried = ntried + 1; g%tried(ntried) = i
      if (try_candidate(g, i, mx, my, mz, g2)) then
        status = 1; return
      end if
      if (ntried == MAX_CAND) then
        status = 0; return
      end if
    end do
    status = -1
  end function sample_path

  ! Sort positive integers ascending (in place): insertion sort for short lists,
  ! else LSD radix sort, 11 bits per pass (indices < 2**33).
  subroutine isort(a, n, w)
    integer, intent(inout) :: a(:)
    integer, intent(in) :: n
    integer, intent(inout) :: w(:)          ! work array, size >= n
    integer :: i, j, t, pass, sh, cnt(0:2047), b, s, mx
    if (n < 64) then
      do i = 2, n
        t = a(i); j = i - 1
        do while (j >= 1)
          if (a(j) <= t) exit
          a(j + 1) = a(j); j = j - 1
        end do
        a(j + 1) = t
      end do
      return
    end if
    mx = maxval(a(1:n))
    sh = 0
    do pass = 1, 3
      if (shiftr(mx, sh) == 0) exit
      cnt = 0
      do i = 1, n
        b = iand(shiftr(a(i), sh), 2047)
        cnt(b) = cnt(b) + 1
      end do
      s = 0
      do b = 0, 2047
        t = cnt(b); cnt(b) = s; s = s + t
      end do
      do i = 1, n
        b = iand(shiftr(a(i), sh), 2047)
        cnt(b) = cnt(b) + 1
        w(cnt(b)) = a(i)
      end do
      a(1:n) = w(1:n)
      sh = sh + 11
    end do
  end subroutine isort

  subroutine step(g)
    type(pc_t), intent(inout) :: g
    integer :: n, i, s, far, b0, b1, c0b, c1b, ntot, st, r
    real(dp) :: rn, rn1, mx, my, mz, rgN2, rgT2, g2, gam, dx, dy, dz, d
    real(dp) :: px, py, pz, besterr, bx, by, bz, z, phi, rr, err, fd, dl, delta, lo, hi
    logical :: have

    n = g%n
    rn = real(n, dp); rn1 = real(n + 1, dp)
    if (g%poly) then
      call step_poly(g)
      return
    end if
    mx = g%cs(1, n) / rn; my = g%cs(2, n) / rn; mz = g%cs(3, n) / rn
    rgN2 = pc_rg2(g, n)
    rgT2 = fd_pow(rn1 / g%kf, 2.0_dp / g%df)
    g2 = ((rn1 * rgT2 - rn * rgN2) * rn1) / rn
    if (g%group > 1 .and. g%target > 0) then
      ! law step only where the next group ends (aligned to the target size)
      r = mod(g%target - (n + 1), g%group)
      if (r > 0) then
        r = r + 1                                   ! steps left in this group, this one included
        rgT2 = fd_pow(real(n + r, dp) / g%kf, 2.0_dp / g%df)
        g2 = (real(n + r, dp) * rgT2 - rn * rgN2) / real(r, dp)
        if (g%spread >= 0.0_dp) then
          g2 = g2 * (1.0_dp + g%spread * (2.0_dp * rng_next(g%rng) - 1.0_dp))
        else                                        ! negative spread: inward only (experiment)
          g2 = g2 * (1.0_dp + g%spread * rng_next(g%rng))
        end if
      end if
    end if
    if (.not. (g2 > 0.0_dp)) g2 = 1.0e-6_dp
    gam = sqrt(g2)

    ! Band of radial bins that can hold candidates.
    if (g%waste > g%n) call bins_rebuild(g, mx, my, mz)
    delta = sqrt((mx - g%c0(1))**2 + (my - g%c0(2))**2 + (mz - g%c0(3))**2)
    lo = gam - CONTACT - delta - 1.0e-6_dp
    hi = gam + CONTACT + delta + 1.0e-6_dp
    b0 = max(1, int(floor(lo / BIN_W)) + 1)
    b1 = min(g%nbins, int(floor(hi / BIN_W)) + 1)
    c0b = int(floor((gam - CONTACT - 1.0e-6_dp) / BIN_W)) + 1     ! drift-free bin range
    c1b = int(floor((gam + CONTACT + 1.0e-6_dp) / BIN_W)) + 1
    ntot = 0
    if (b1 >= b0) ntot = sum(g%bcnt(b0:b1))

    ! Exact placement on an intersection circle.
    if (ntot <= EXACT_BAND) then
      if (exact_path(g, b0, b1, c0b, c1b, mx, my, mz, g2, gam)) return
    else
      st = sample_path(g, b0, c0b, c1b, ntot, mx, my, mz, g2, gam)
      if (st == 1) return
      if (st == -1) then
        if (exact_path(g, b0, b1, c0b, c1b, mx, my, mz, g2, gam)) return
      end if
    end if

    ! Fallback: best of random contact positions (closest to Gamma).
    have = .false.; besterr = huge(1.0_dp)
    bx = 0; by = 0; bz = 0
    do s = 1, 400
      i = int(floor(rng_next(g%rng) * rn)) + 1
      z = 2.0_dp * rng_next(g%rng) - 1.0_dp
      phi = 2.0_dp * PI * rng_next(g%rng)
      rr = sqrt(1.0_dp - z * z)
      px = g%pos(1, i) + jkr_cd * rr * fd_cos(phi)
      py = g%pos(2, i) + jkr_cd * rr * fd_sin(phi)
      pz = g%pos(3, i) + jkr_cd * z
      dx = px - mx; dy = py - my; dz = pz - mz
      err = abs(sqrt(dx * dx + dy * dy + dz * dz) - gam)
      if (err < besterr) then
        if (free_at(g, px, py, pz)) then
          have = .true.; bx = px; by = py; bz = pz; besterr = err
        end if
      end if
    end do
    if (have) then
      call add(g, bx, by, bz)
      return
    end if

    ! Guaranteed placement: radially outside the farthest monomer.
    far = 1; fd = -1.0_dp
    do i = 1, n
      dx = g%pos(1, i) - mx; dy = g%pos(2, i) - my; dz = g%pos(3, i) - mz
      d = dx * dx + dy * dy + dz * dz
      if (d > fd) then
        fd = d; far = i
      end if
    end do
    dx = g%pos(1, far) - mx; dy = g%pos(2, far) - my; dz = g%pos(3, far) - mz
    dl = sqrt(dx * dx + dy * dy + dz * dz)
    if (dl < 1.0e-9_dp) then
      dx = 1.0_dp; dy = 0.0_dp; dz = 0.0_dp; dl = 1.0_dp
    end if
    call add(g, g%pos(1, far) + jkr_cd * dx / dl, g%pos(2, far) + jkr_cd * dy / dl, &
             g%pos(3, far) + jkr_cd * dz / dl)
  end subroutine step

  ! Polydisperse step: the new monomer n+1 (radius rad(n+1), mass m ~ rad^3) is placed at
  ! the distance Gamma from the mass centre that makes the mass-weighted R_g of the centres
  ! follow the law in mass form, M / mref = kf R_g^Df (r_p,geo = 1, mref = mean particle mass):
  !   M^2 R_g^2 = M m_A R_A^2 + Gamma^2 m_A m    (M = m_A + m; the new monomer has R = 0),
  ! touching an earlier monomer i at distance rad(i) + rad(n+1). Same candidate paths and
  ! fallbacks as the monodisperse step, with the band widened by the largest radius.
  subroutine step_poly(g)
    type(pc_t), intent(inout) :: g
    integer :: n, i, s, far, b0, b1, c0b, c1b, ntot, st
    real(dp) :: ma, m, mt, rn1, mx, my, mz, rgN2, rgT2, g2, gam, dx, dy, dz, d, w
    real(dp) :: px, py, pz, besterr, bx, by, bz, z, phi, rr, err, fd, dl, delta, lo, hi, ci
    logical :: have
    n = g%n
    rn1 = real(n + 1, dp)
    ma = g%ms(n); m = g%rad(n + 1) ** 3; mt = ma + m
    mx = g%cs(1, n) / ma; my = g%cs(2, n) / ma; mz = g%cs(3, n) / ma
    rgN2 = pc_rg2(g, n)
    ! mass form: N_eff = M / mref (mref = mean particle mass of the whole aggregate), so every
    ! step is feasible like a monodisperse one, and the finished aggregate (M = cap mref) obeys
    ! the count form as well
    rgT2 = fd_pow((mt / g%mref) / g%kf, 2.0_dp / g%df)
    g2 = (mt * mt * rgT2 - mt * ma * rgN2) / (ma * m)
    if (.not. (g2 > 0.0_dp)) g2 = 1.0e-6_dp
    gam = sqrt(g2)
    w = g%rmaxr + g%rad(n + 1)                     ! widest possible contact distance
    if (g%waste > g%n) call bins_rebuild(g, mx, my, mz)
    delta = sqrt((mx - g%c0(1))**2 + (my - g%c0(2))**2 + (mz - g%c0(3))**2)
    lo = gam - w - delta - 1.0e-6_dp
    hi = gam + w + delta + 1.0e-6_dp
    b0 = max(1, int(floor(lo / BIN_W)) + 1)
    b1 = min(g%nbins, int(floor(hi / BIN_W)) + 1)
    c0b = int(floor((gam - w - 1.0e-6_dp) / BIN_W)) + 1
    c1b = int(floor((gam + w + 1.0e-6_dp) / BIN_W)) + 1
    ntot = 0
    if (b1 >= b0) ntot = sum(g%bcnt(b0:b1))
    if (ntot <= EXACT_BAND) then
      if (exact_path(g, b0, b1, c0b, c1b, mx, my, mz, g2, gam)) return
    else
      st = sample_path(g, b0, c0b, c1b, ntot, mx, my, mz, g2, gam)
      if (st == 1) return
      if (st == -1) then
        if (exact_path(g, b0, b1, c0b, c1b, mx, my, mz, g2, gam)) return
      end if
    end if
    ! fallback: best of random contact positions (closest to Gamma)
    have = .false.; besterr = huge(1.0_dp)
    bx = 0; by = 0; bz = 0
    do s = 1, 400
      i = int(floor(rng_next(g%rng) * real(n, dp))) + 1
      ci = cdist(g, i)
      z = 2.0_dp * rng_next(g%rng) - 1.0_dp
      phi = 2.0_dp * PI * rng_next(g%rng)
      rr = sqrt(1.0_dp - z * z)
      px = g%pos(1, i) + ci * rr * fd_cos(phi)
      py = g%pos(2, i) + ci * rr * fd_sin(phi)
      pz = g%pos(3, i) + ci * z
      dx = px - mx; dy = py - my; dz = pz - mz
      err = abs(sqrt(dx * dx + dy * dy + dz * dz) - gam)
      if (err < besterr) then
        if (free_at(g, px, py, pz)) then
          have = .true.; bx = px; by = py; bz = pz; besterr = err
        end if
      end if
    end do
    if (have) then
      call add(g, bx, by, bz)
      return
    end if
    ! guaranteed placement: radially outside the farthest monomer
    far = 1; fd = -1.0_dp
    do i = 1, n
      dx = g%pos(1, i) - mx; dy = g%pos(2, i) - my; dz = g%pos(3, i) - mz
      d = sqrt(dx * dx + dy * dy + dz * dz) + g%rad(i)
      if (d > fd) then
        fd = d; far = i
      end if
    end do
    dx = g%pos(1, far) - mx; dy = g%pos(2, far) - my; dz = g%pos(3, far) - mz
    dl = sqrt(dx * dx + dy * dy + dz * dz)
    if (dl < 1.0e-9_dp) then
      dx = 1.0_dp; dy = 0.0_dp; dz = 0.0_dp; dl = 1.0_dp
    end if
    ci = cdist(g, far)
    call add(g, g%pos(1, far) + ci * dx / dl, g%pos(2, far) + ci * dy / dl, g%pos(3, far) + ci * dz / dl)
  end subroutine step_poly

  ! Grow to ntarget monomers. If progress > 0, print "PROGRESS done total" about
  ! every `progress` monomers.
  subroutine pc_extend(g, ntarget, progress)
    use, intrinsic :: iso_fortran_env, only: output_unit
    type(pc_t), intent(inout) :: g
    integer, intent(in) :: ntarget
    integer, intent(in), optional :: progress
    integer :: every
    every = 0
    if (present(progress)) every = progress
    g%target = ntarget
    do while (g%n < ntarget)
      call step(g)
      if (every > 0) then
        if (mod(g%n, every) == 0 .or. g%n == ntarget) then
          write(output_unit, '(a,i0,1x,i0,a,i0,a,i0)') 'PROGRESS ', g%n, ntarget, ' | particle-cluster ', g%n, ' / ', ntarget
          flush(output_unit)
        end if
      end if
    end do
  end subroutine pc_extend

  ! Fitted Df and kf from prefixes, log-spaced from k/8 to k.
  subroutine pc_fit_df(g, k, df, kf, ok)
    type(pc_t), intent(in) :: g
    integer, intent(in) :: k
    real(dp), intent(out) :: df, kf
    logical, intent(out) :: ok
    integer :: k0, steps, s, kk, m
    real(dp) :: sx, sy, sxx, sxy, rg, xx, yy, slope
    ok = .false.; df = 0; kf = 0
    if (k < 16) return
    k0 = max(8, k / 8)
    steps = min(60, k - k0)
    sx = 0; sy = 0; sxx = 0; sxy = 0; m = 0
    do s = 0, steps
      kk = int(floor(real(k0, dp) * fd_pow(real(k, dp) / real(k0, dp), real(s, dp) / real(steps, dp)) + 0.5_dp))
      rg = sqrt(pc_rg2(g, kk))
      if (rg <= 0) cycle
      xx = log(rg); yy = log(real(kk, dp))
      sx = sx + xx; sy = sy + yy; sxx = sxx + xx * xx; sxy = sxy + xx * yy; m = m + 1
    end do
    slope = (m * sxy - sx * sy) / (m * sxx - sx * sx)
    df = slope
    kf = exp((sy - slope * sx) / m)
    ok = .true.
  end subroutine pc_fit_df

end module ff_pc
