! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! fastfrac-check: measure and verify a finished run directory without Python, for very large
! N (written for 1e9; memory about 60 bytes per monomer, see below). Reads run.txt, pos.npy,
! rad.npy and tree.npy and reports
!  - data: finite coordinates, coordinate range
!  - global: centre of mass, R_g (mass-weighted), law ratio N / (k_f R_g^D_f), principal radii,
!    R1/R3, outer radius, filling factor
!  - merge tree: R_g of every node recomputed from the final positions and its law ratio (per
!    round), layout (children tile their parent, leaves tile 1..N), D_f fit over the nodes
!  - contacts of all monomers: overlaps, exact contacts, coordination numbers, connectivity
!  - pair distances from sampled centres, with the definitions of fastfrac.measure: mass-radius
!    slope (3a ... 0.7 R_g, and per decade), hydrodynamic radius (Kirkwood)
! Results on stdout and in RUNDIR/check/: check.txt, mass_radius.csv, tree_rounds.csv.
!
!   fastfrac-check RUNDIR [--centres=M] [--groups=8] [--seed=1] [--skip=tree,contacts,pairs]
!
! Memory: positions 24 B, contact grid ~20-36 B, union-find 4 B, leaf coverage 1 B per monomer
! (+ 8 B radii for polydisperse runs). Threads: OMP_NUM_THREADS.
program fastfrac_check
  use ff_kinds, only: dp, i8
  use ff_rng, only: rng_t, rng_seed, rng_next
  use ff_grid, only: grid_t, grid_init, grid_insert, grid_free, grid_cell_slot, grid_head
  use ff_jkr, only: jkr_set, jkr_ceq
  use ff_proj, only: proj_area, area_maxdir
  use omp_lib, only: omp_get_wtime, omp_get_max_threads
  implicit none

  ! pair-histogram binning of fastfrac.measure
  real(dp), parameter :: DR_LIN = 0.01_dp, R_LIN = 100.005_dp
  integer, parameter :: LOG_PER_DECADE = 1000
  real(dp), parameter :: CONTACT_TOL = 1.0e-6_dp    ! contact: d <= (r_i + r_j)(1 + tol), as measure.contacts
  real(dp), parameter :: EXACT_TOL = 1.0e-9_dp      ! exact contact / overlap threshold (relative)
  integer, parameter :: MAXDEG = 31

  character(len=1024) :: rundir, arg, skip = ''
  character(len=256) :: areadir = ''
  integer :: n, nnode = 0, ncentres = 0, ngroups = 8, i, ios, u
  integer(i8) :: seed = 1
  real(dp) :: df, kf, sigma_g, t0, rg, rmaxrad, mref, invmref
  logical :: mono, have_tree
  real(dp), allocatable :: pos(:, :), rad(:), tree(:, :), rgnode(:)
  integer(i8) :: shp(2)

  call get_command_argument(1, rundir)
  if (len_trim(rundir) == 0 .or. rundir(1:2) == '--') then
    write(*, '(a)') 'usage: fastfrac-check RUNDIR [--centres=M] [--groups=8] [--seed=1] [--skip=tree,contacts,pairs]'
    stop 1
  end if
  do i = 2, command_argument_count()
    call get_command_argument(i, arg)
    if (arg(1:10) == '--centres=') then
      read(arg(11:), *, iostat=ios) ncentres
    else if (arg(1:9) == '--groups=') then
      read(arg(10:), *, iostat=ios) ngroups
    else if (arg(1:7) == '--seed=') then
      read(arg(8:), *, iostat=ios) seed
    else if (arg(1:7) == '--skip=') then
      skip = arg(8:); ios = 0
    else if (arg(1:7) == '--area=') then
      areadir = arg(8:); ios = 0
    else
      ios = 1
    end if
    if (ios /= 0) then
      write(*, '(a)') 'bad argument: ' // trim(arg)
      stop 1
    end if
  end do

  call make_out_dir()
  open(newunit=u, file=trim(rundir) // '/check/check.txt', status='replace', action='write')
  t0 = omp_get_wtime()
  call say('fastfrac-check ' // trim(rundir) // '   threads ' // istr(omp_get_max_threads()))

  ! ---- run.txt and data
  if (len_trim(areadir) > 0) then                 ! --area=X,Y,Z: exact projected area, then stop
    n = nint(kv_real('n'))
    call npy_read2(trim(rundir) // '/pos.npy', pos, shp)
    if (shp(2) /= 3 .or. shp(1) /= n) call die('pos.npy: shape does not match N from run.txt')
    if (exists(trim(rundir) // '/rad.npy')) then
      call npy_read1(trim(rundir) // '/rad.npy', rad, n)
    else
      allocate(rad(n))
      rad = 1.0_dp
    end if
    block
      real(dp) :: adir(3), alen, amax, aseed
      logical :: uneq
      uneq = .not. all(rad == 1.0_dp)
      if (trim(areadir) == 'max') then            ! direction of the largest area
        call area_maxdir(n, pos, rad, uneq, adir, amax, aseed)
        write(*, '(a,es24.16e3,a,3(1x,es24.16e3))') 'proj_area_max ', amax, '  dir', adir
        write(*, '(a,es24.16e3)') 'proj_area_inertia ', aseed
      else
        read(areadir, *, iostat=ios) adir
        if (ios /= 0) call die('--area: expected three comma-separated components, or max')
        alen = sqrt(sum(adir ** 2))
        if (.not. (alen > 0.0_dp)) call die('--area: direction must not be zero')
        write(*, '(a,es24.16e3)') 'proj_area ', proj_area(n, pos, rad, uneq, adir / alen)
      end if
    end block
    stop 0
  end if
  n = nint(kv_real('n')); df = kv_real('df'); kf = kv_real('kf'); sigma_g = kv_real('sigma_g')
  ! JKR equilibrium contacts: all contact and overlap checks compare against
  ! d_eq = r_i + r_j - d0 (2 R)^(1/3) (ff_jkr); absent key (older runs) = 0 = point contacts.
  call jkr_set(kv_real_opt('jkr_d0', 0.0_dp))
  call say('run.txt: method ' // trim(kv_str('method')) // ', N ' // istr(n) // ', D_f ' // fstr(df) // &
           ', k_f ' // fstr(kf) // ', sigma_g ' // fstr(sigma_g) // ', seed ' // trim(kv_str('seed')) // &
           ', build ' // trim(kv_str('build')) // ', ' // trim(kv_str('build_seconds')) // ' s')
  call npy_read2(trim(rundir) // '/pos.npy', pos, shp)
  if (shp(2) /= 3 .or. shp(1) /= n) call die('pos.npy: shape does not match N from run.txt')
  mono = .true.
  if (exists(trim(rundir) // '/rad.npy')) then
    call npy_read1(trim(rundir) // '/rad.npy', rad, n)
    mono = all(rad == 1.0_dp)
    if (mono) deallocate(rad)
  end if
  rmaxrad = 1.0_dp; mref = 1.0_dp
  if (.not. mono) then
    rmaxrad = maxval(rad); mref = sum(rad ** 3) / real(n, dp)
  end if
  invmref = 1.0_dp / mref
  have_tree = exists(trim(rundir) // '/tree.npy')
  if (have_tree) then
    call npy_read2(trim(rundir) // '/tree.npy', tree, shp)
    nnode = int(shp(1))
  end if
  call say('loaded ' // istr(n) // ' monomers' // trim(merge(' (equal)       ', ' (polydisperse)', mono)) // &
           ', ' // istr(merge(nnode, 0, have_tree)) // ' tree nodes  [' // tstr() // ']')

  call check_data()
  call check_global()
  if (have_tree .and. index(skip, 'tree') == 0) call check_tree()
  if (index(skip, 'contacts') == 0) call check_contacts()
  if (index(skip, 'pairs') == 0) call check_pairs()
  call say('done  [' // tstr() // ']')
  close(u)

contains

  ! ---------------------------------------------------------------- output helpers
  subroutine say(s)
    character(len=*), intent(in) :: s
    write(*, '(a)') trim(s)
    flush(6)
    write(u, '(a)') trim(s)
  end subroutine say

  subroutine die(s)
    character(len=*), intent(in) :: s
    write(*, '(a)') 'fastfrac-check: ' // trim(s)
    error stop 1
  end subroutine die

  function istr(k) result(s)
    integer, intent(in) :: k
    character(len=:), allocatable :: s
    character(len=24) :: b
    write(b, '(i0)') k
    s = trim(b)
  end function istr

  function i8str(k) result(s)
    integer(i8), intent(in) :: k
    character(len=:), allocatable :: s
    character(len=24) :: b
    write(b, '(i0)') k
    s = trim(b)
  end function i8str

  function fstr(x) result(s)       ! 8 significant digits
    real(dp), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: b
    write(b, '(g0.8)') x
    s = trim(adjustl(b))
  end function fstr

  function estr(x) result(s)       ! e.g. 1.2e-15
    real(dp), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: b
    write(b, '(es9.2e2)') x
    s = trim(adjustl(b))
  end function estr

  function tstr() result(s)
    character(len=:), allocatable :: s
    character(len=32) :: b
    write(b, '(f0.1)') omp_get_wtime() - t0
    s = lead0(trim(b)) // ' s'
  end function tstr

  logical function exists(path)
    character(len=*), intent(in) :: path
    inquire(file=path, exist=exists)
  end function exists

  subroutine make_out_dir()
    integer :: st, cst
    call execute_command_line('mkdir -p "' // trim(rundir) // '/check"', exitstat=st, cmdstat=cst)
    if (st /= 0 .or. cst /= 0) call die('cannot create ' // trim(rundir) // '/check')
  end subroutine make_out_dir

  ! mass of monomer i in units of the mean mass (1 for equal monomers)
  pure real(dp) function wt(i)
    integer, intent(in) :: i
    if (mono) then
      wt = 1.0_dp
    else
      wt = rad(i) ** 3 * invmref
    end if
  end function wt

  pure real(dp) function rr(i)
    integer, intent(in) :: i
    if (mono) then
      rr = 1.0_dp
    else
      rr = rad(i)
    end if
  end function rr

  ! ---------------------------------------------------------------- run.txt
  function kv_str(key) result(v)
    character(len=*), intent(in) :: key
    character(len=:), allocatable :: v
    character(len=2048) :: line
    integer :: uu, st, eq
    v = ''
    open(newunit=uu, file=trim(rundir) // '/run.txt', status='old', action='read', iostat=st)
    if (st /= 0) call die('cannot read ' // trim(rundir) // '/run.txt')
    do
      read(uu, '(a)', iostat=st) line
      if (st /= 0) exit
      eq = index(line, ' = ')
      if (eq > 0) then
        if (line(1:eq - 1) == key) then
          v = trim(line(eq + 3:)); exit
        end if
      end if
    end do
    close(uu)
  end function kv_str

  real(dp) function kv_real(key)
    character(len=*), intent(in) :: key
    character(len=:), allocatable :: v
    integer :: st
    v = kv_str(key)
    read(v, *, iostat=st) kv_real
    if (st /= 0) call die('run.txt: no number for ' // key)
  end function kv_real

  ! Like kv_real, but returns a default when the key is absent (older runs).
  real(dp) function kv_real_opt(key, def)
    character(len=*), intent(in) :: key
    real(dp), intent(in) :: def
    character(len=:), allocatable :: v
    integer :: st
    kv_real_opt = def
    v = kv_str(key)
    if (len(v) == 0) return
    read(v, *, iostat=st) kv_real_opt
    if (st /= 0) call die('run.txt: no number for ' // key)
  end function kv_real_opt

  ! ---------------------------------------------------------------- .npy (little-endian f8, C order)
  subroutine npy_open(path, uu, shp, nd)
    character(len=*), intent(in) :: path
    integer, intent(out) :: uu, nd
    integer(i8), intent(out) :: shp(2)
    character(len=10) :: pre
    character(len=:), allocatable :: hdr
    integer :: hl, st, p, q, k
    character(len=4) :: b4
    open(newunit=uu, file=path, access='stream', form='unformatted', status='old', action='read', iostat=st)
    if (st /= 0) call die('cannot open ' // path)
    read(uu) pre(1:8)
    if (pre(2:6) /= 'NUMPY') call die(path // ': not a .npy file')
    if (ichar(pre(7:7)) == 1) then
      read(uu) pre(9:10)
      hl = ichar(pre(9:9)) + 256 * ichar(pre(10:10))
    else
      read(uu) b4
      hl = ichar(b4(1:1)) + 256 * ichar(b4(2:2)) + 65536 * ichar(b4(3:3))
    end if
    allocate(character(len=hl) :: hdr)
    read(uu) hdr
    if (index(hdr, "'<f8'") == 0) call die(path // ': dtype is not little-endian float64')
    if (index(hdr, "'fortran_order': False") == 0) call die(path // ': Fortran order not supported')
    p = index(hdr, "'shape': (") + 10
    q = p + index(hdr(p:), ')') - 2
    shp = 1; nd = 0
    do while (p <= q)
      k = index(hdr(p:q), ',')
      if (k == 0) k = q - p + 2
      if (len_trim(hdr(p:p + k - 2)) > 0) then
        nd = nd + 1
        read(hdr(p:p + k - 2), *) shp(nd)
      end if
      p = p + k
    end do
  end subroutine npy_open

  ! (rows, cols) C order -> a(cols, rows); read in pieces of ~80 MB
  subroutine npy_read2(path, a, shp)
    character(len=*), intent(in) :: path
    real(dp), allocatable, intent(out) :: a(:, :)
    integer(i8), intent(out) :: shp(2)
    integer :: uu, nd
    integer(i8) :: s, e, step
    call npy_open(path, uu, shp, nd)
    if (nd /= 2) call die(path // ': expected a 2-D array')
    allocate(a(shp(2), shp(1)))
    step = max(1_i8, 10000000_i8 / shp(2))
    do s = 1, shp(1), step
      e = min(shp(1), s + step - 1)
      read(uu) a(:, s:e)
    end do
    close(uu)
  end subroutine npy_read2

  subroutine npy_read1(path, a, nexp)
    character(len=*), intent(in) :: path
    real(dp), allocatable, intent(out) :: a(:)
    integer, intent(in) :: nexp
    integer :: uu, nd
    integer(i8) :: shp(2), s, e
    call npy_open(path, uu, shp, nd)
    if (nd /= 1 .or. shp(1) /= nexp) call die(path // ': shape does not match N')
    allocate(a(shp(1)))
    do s = 1, shp(1), 10000000_i8
      e = min(shp(1), s + 9999999_i8)
      read(uu) a(s:e)
    end do
    close(uu)
  end subroutine npy_read1

  ! ---------------------------------------------------------------- data
  subroutine check_data()
    integer :: nbad
    real(dp) :: lo(3), hi(3)
    nbad = 0
    lo = huge(1.0_dp); hi = -huge(1.0_dp)
    !$omp parallel do reduction(+:nbad) reduction(min:lo) reduction(max:hi)
    do i = 1, n
      if (.not. (abs(pos(1, i)) <= huge(1.0_dp) .and. abs(pos(2, i)) <= huge(1.0_dp) .and. &
                 abs(pos(3, i)) <= huge(1.0_dp))) then
        nbad = nbad + 1
      else
        lo = min(lo, pos(:, i)); hi = max(hi, pos(:, i))
      end if
    end do
    !$omp end parallel do
    call say('')
    call say('DATA')
    call say('  non-finite coordinates   ' // istr(nbad) // merge('   OK  ', '   FAIL', nbad == 0))
    call say('  coordinate range         x ' // fstr(lo(1)) // ' .. ' // fstr(hi(1)) // ',  y ' // fstr(lo(2)) // &
             ' .. ' // fstr(hi(2)) // ',  z ' // fstr(lo(3)) // ' .. ' // fstr(hi(3)))
    if (nbad > 0) call die('non-finite coordinates, stopping')
  end subroutine check_data

  ! ---------------------------------------------------------------- global shape
  subroutine check_global()
    real(dp) :: m, c(3), t(3, 3), q(3), ev(3), vol, rout, w, sxx, syy, szz, sxy, sxz, syz
    m = 0; c = 0
    !$omp parallel do reduction(+:m, c) private(w)
    do i = 1, n
      w = wt(i)
      m = m + w; c = c + w * pos(:, i)
    end do
    !$omp end parallel do
    c = c / m
    sxx = 0; syy = 0; szz = 0; sxy = 0; sxz = 0; syz = 0; rout = 0; vol = 0
    !$omp parallel do reduction(+:sxx, syy, szz, sxy, sxz, syz, vol) reduction(max:rout) private(w, q)
    do i = 1, n
      w = wt(i); q = pos(:, i) - c
      sxx = sxx + w * q(1) * q(1); syy = syy + w * q(2) * q(2); szz = szz + w * q(3) * q(3)
      sxy = sxy + w * q(1) * q(2); sxz = sxz + w * q(1) * q(3); syz = syz + w * q(2) * q(3)
      rout = max(rout, sqrt(q(1) * q(1) + q(2) * q(2) + q(3) * q(3)) + rr(i))
      vol = vol + rr(i) ** 3
    end do
    !$omp end parallel do
    t = reshape([sxx, sxy, sxz, sxy, syy, syz, sxz, syz, szz], [3, 3]) / m
    call eig3(t, ev)
    ev = max(ev, 0.0_dp)
    rg = sqrt(sum(ev))
    call say('')
    call say('GLOBAL')
    call say('  centre of mass           ' // estr(c(1)) // ' ' // estr(c(2)) // ' ' // estr(c(3)) // &
             '   (builder centres at 0)')
    call say('  R_g                      ' // fstr(rg) // '   run.txt ' // trim(kv_str('rg')))
    call say('  law ratio N/(k_f R_g^D_f) ' // fstr(real(n, dp) / (kf * rg ** df)) // '   |ratio - 1| = ' // &
             estr(abs(real(n, dp) / (kf * rg ** df) - 1.0_dp)))
    call say('  expected R_g (N/k_f)^(1/D_f) ' // fstr((real(n, dp) / kf) ** (1.0_dp / df)))
    call say('  principal radii R1 R2 R3 ' // fstr(sqrt(ev(1))) // ' ' // fstr(sqrt(ev(2))) // ' ' // fstr(sqrt(ev(3))) // &
             '   R1/R3 = ' // fstr(sqrt(ev(1) / max(ev(3), tiny(1.0_dp)))))
    call say('  outer radius R_out       ' // fstr(rout) // '   R_out/R_g = ' // fstr(rout / rg))
    call say('  filling factor           ' // estr(vol / (sqrt(5.0_dp / 3.0_dp) * rg) ** 3))
    call say('  [' // tstr() // ']')
  end subroutine check_global

  ! eigenvalues of a symmetric 3x3 matrix, descending (cyclic Jacobi)
  subroutine eig3(a_in, ev)
    real(dp), intent(in) :: a_in(3, 3)
    real(dp), intent(out) :: ev(3)
    real(dp) :: a(3, 3), th, t, c, s, tau, apq
    integer :: sweep, p, q, r
    a = a_in
    do sweep = 1, 60
      if (abs(a(1, 2)) + abs(a(1, 3)) + abs(a(2, 3)) <= 1.0e-300_dp) exit
      do p = 1, 2
        do q = p + 1, 3
          apq = a(p, q)
          if (apq == 0) cycle
          th = (a(q, q) - a(p, p)) / (2 * apq)
          t = sign(1.0_dp, th) / (abs(th) + sqrt(th * th + 1))
          c = 1 / sqrt(t * t + 1); s = t * c; tau = s / (1 + c)
          a(p, p) = a(p, p) - t * apq; a(q, q) = a(q, q) + t * apq
          a(p, q) = 0; a(q, p) = 0
          do r = 1, 3
            if (r == p .or. r == q) cycle
            th = a(r, p)
            a(r, p) = th - s * (a(r, q) + tau * th); a(p, r) = a(r, p)
            a(r, q) = a(r, q) + s * (th - tau * a(r, q)); a(q, r) = a(r, q)
          end do
        end do
      end do
    end do
    ev = [a(1, 1), a(2, 2), a(3, 3)]
    do p = 1, 2              ! sort descending
      do q = p + 1, 3
        if (ev(q) > ev(p)) then
          th = ev(p); ev(p) = ev(q); ev(q) = th
        end if
      end do
    end do
  end subroutine eig3

  ! ---------------------------------------------------------------- merge tree
  ! Mass-weighted R_g of monomers s .. s + c - 1 (two passes; parallel inside for large nodes).
  real(dp) function rg_range(s, c) result(r)
    integer, intent(in) :: s, c
    real(dp) :: m, x(3), q(3), s2, w
    integer :: j
    m = 0; x = 0; s2 = 0
    !$omp parallel do reduction(+:m, x) private(w) if(c > 200000)
    do j = s, s + c - 1
      w = wt(j); m = m + w; x = x + w * pos(:, j)
    end do
    !$omp end parallel do
    x = x / m
    !$omp parallel do reduction(+:s2) private(w, q) if(c > 200000)
    do j = s, s + c - 1
      w = wt(j); q = pos(:, j) - x
      s2 = s2 + w * (q(1) * q(1) + q(2) * q(2) + q(3) * q(3))
    end do
    !$omp end parallel do
    r = sqrt(s2 / m)
  end function rg_range

  subroutine check_tree()
    integer :: k, st, cnt, ka, kb, rnd, oc, nr, nlayout, nleaf, nfit, nbadcov, j, nroot, ut, maxr
    integer, allocatable :: nodes(:), noc(:, :), order(:)
    integer(1), allocatable :: cov(:)
    real(dp), allocatable :: lmin(:), lmax(:), amean(:), amax(:), nmean(:)
    real(dp) :: lr, rgdev, lawdev, lawdev_leaf, sx, sy, sxx, sxy, slope, icpt
    maxr = max(0, nint(maxval(tree(6, :))))
    allocate(nodes(0:maxr), noc(0:maxr, -1:3), lmin(0:maxr), lmax(0:maxr), amean(0:maxr), amax(0:maxr), nmean(0:maxr))
    allocate(rgnode(nnode), order(nnode))
    ! largest nodes first: they run with parallel loops inside, the many small ones in parallel
    call sort_nodes_by_count(order)
    do k = 1, nnode
      if (nint(tree(3, order(k))) < 200000) exit
      rgnode(order(k)) = rg_range(nint(tree(2, order(k))), nint(tree(3, order(k))))
    end do
    !$omp parallel do schedule(dynamic, 64) private(j)
    do j = k, nnode
      rgnode(order(j)) = rg_range(nint(tree(2, order(j))), nint(tree(3, order(j))))
    end do
    !$omp end parallel do

    nodes = 0; noc = 0; lmin = huge(1.0_dp); lmax = -huge(1.0_dp); amean = 0; amax = 0; nmean = 0
    nlayout = 0; nleaf = 0; nroot = 0; rgdev = 0; lawdev = 0; lawdev_leaf = 0; nr = 0
    sx = 0; sy = 0; sxx = 0; sxy = 0; nfit = 0
    allocate(cov(n)); cov = 0
    do k = 1, nnode
      st = nint(tree(2, k)); cnt = nint(tree(3, k)); ka = nint(tree(4, k)); kb = nint(tree(5, k))
      rnd = max(0, nint(tree(6, k))); oc = max(-1, min(3, nint(tree(10, k))))
      nr = max(nr, rnd)
      if (st < 1 .or. cnt < 1 .or. st + cnt - 1 > n) then
        nlayout = nlayout + 1; cycle
      end if
      if (cnt == n) nroot = nroot + 1
      rgdev = max(rgdev, abs(rgnode(k) - tree(7, k)) / max(rgnode(k), tiny(1.0_dp)))
      lr = real(cnt, dp) / (kf * rgnode(k) ** df)
      nodes(rnd) = nodes(rnd) + 1; noc(rnd, oc) = noc(rnd, oc) + 1
      nmean(rnd) = nmean(rnd) + cnt
      amean(rnd) = amean(rnd) + tree(11, k); amax(rnd) = max(amax(rnd), tree(11, k))
      lmin(rnd) = min(lmin(rnd), lr); lmax(rnd) = max(lmax(rnd), lr)
      if (ka == 0) then
        lawdev_leaf = max(lawdev_leaf, abs(lr - 1)); nleaf = nleaf + 1
        cov(st:st + cnt - 1) = cov(st:st + cnt - 1) + 1_1
      else if (oc == 0) then
        lawdev = max(lawdev, abs(lr - 1))
      end if
      if (cnt >= 8 .and. rgnode(k) > 0) then
        sx = sx + log(rgnode(k)); sy = sy + log(real(cnt, dp))
        sxx = sxx + log(rgnode(k)) ** 2; sxy = sxy + log(rgnode(k)) * log(real(cnt, dp)); nfit = nfit + 1
      end if
      ! children: inside the parent, disjoint, counts add up (child_b = 0: grown by monomers)
      if (ka > 0 .and. kb > 0) then
        if (.not. (nint(tree(3, ka)) + nint(tree(3, kb)) == cnt .and. inside(ka, st, cnt) .and. &
                   inside(kb, st, cnt) .and. disjoint(ka, kb))) nlayout = nlayout + 1
      else if (ka > 0) then
        if (.not. inside(ka, st, cnt)) nlayout = nlayout + 1
      end if
    end do
    nbadcov = count(cov /= 1)
    deallocate(cov)
    slope = (nfit * sxy - sx * sy) / (nfit * sxx - sx * sx); icpt = (sy - slope * sx) / nfit

    call say('')
    call say('MERGE TREE (R_g of every node recomputed from the final positions)')
    call say('  nodes ' // istr(nnode) // ', leaves ' // istr(nleaf) // ', rounds ' // istr(nr) // &
             ', merges exact/relaxed/ballistic/grown ' // istr(sum(noc(:, 0))) // '/' // istr(sum(noc(:, 1))) // &
             '/' // istr(sum(noc(:, 2))) // '/' // istr(sum(noc(:, 3))))
    call say('  layout: root covers 1..N ' // merge('yes', 'NO ', nroot == 1) // &
             ', leaves tile 1..N ' // merge('yes', 'NO ', nbadcov == 0) // ' (' // istr(nbadcov) // &
             ' monomers not covered once), bad parent/child ranges ' // istr(nlayout) // &
             merge('   OK  ', '   FAIL', nroot == 1 .and. nbadcov == 0 .and. nlayout == 0))
    call say('  tree R_g vs recomputed   max rel dev ' // estr(rgdev) // merge('   OK  ', '   FAIL', rgdev < 1.0e-9_dp))
    call say('  law, exact merges        max |N/(k_f R_g^D_f) - 1| = ' // estr(lawdev) // &
             merge('   OK  ', '   FAIL', lawdev < 1.0e-9_dp))
    call say('  law, leaves (subclusters) max |N/(k_f R_g^D_f) - 1| = ' // estr(lawdev_leaf) // &
             '  (informational: small pieces need not obey the law)')
    call say('  D_f fit over nodes N >= 8: D_f = ' // fstr(slope) // ', k_f = ' // fstr(exp(icpt)) // &
             '  (' // istr(nfit) // ' nodes)')
    call say('  round  nodes      mean N  exact relax ball grown  law ratio min .. max            attempts mean / max')
    open(newunit=ut, file=trim(rundir) // '/check/tree_rounds.csv', status='replace', action='write')
    write(ut, '(a)') 'round,nodes,mean_n,exact,relaxed,ballistic,grown,law_ratio_min,law_ratio_max,attempts_mean,attempts_max'
    do k = 0, nr
      if (nodes(k) == 0) cycle
      call say('  ' // pad(istr(k), 5) // pad(istr(nodes(k)), 7) // pad(fstr0(nmean(k) / nodes(k)), 12) // &
               pad(istr(noc(k, 0)), 7) // pad(istr(noc(k, 1)), 6) // pad(istr(noc(k, 2)), 5) // pad(istr(noc(k, 3)), 6) // &
               '  ' // fstr(lmin(k)) // ' .. ' // fstr(lmax(k)) // '   ' // fstr0(amean(k) / nodes(k)) // ' / ' // fstr0(amax(k)))
      write(ut, '(i0,",",i0,",",es24.16,4(",",i0),4(",",es24.16))') k, nodes(k), nmean(k) / nodes(k), noc(k, 0:3), &
        lmin(k), lmax(k), amean(k) / nodes(k), amax(k)
    end do
    close(ut)
    call say('  [' // tstr() // ']')
  end subroutine check_tree

  function pct(x) result(s)
    real(dp), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: b
    write(b, '(f0.4)') x
    s = lead0(trim(b))
  end function pct

  function pad(s, w) result(o)
    character(len=*), intent(in) :: s
    integer, intent(in) :: w
    character(len=:), allocatable :: o
    o = repeat(' ', max(0, w - len(s))) // s
  end function pad

  function fstr0(x) result(s)      ! fixed, one decimal
    real(dp), intent(in) :: x
    character(len=:), allocatable :: s
    character(len=32) :: b
    write(b, '(f0.1)') x
    s = lead0(trim(b))
  end function fstr0

  function lead0(t) result(s)      ! gfortran writes .5 for 0.5
    character(len=*), intent(in) :: t
    character(len=:), allocatable :: s
    s = t
    if (t(1:1) == '.') s = '0' // t
    if (len(t) > 1) then
      if (t(1:2) == '-.') s = '-0' // t(2:)
    end if
  end function lead0

  logical function inside(k, st, cnt)
    integer, intent(in) :: k, st, cnt
    inside = nint(tree(2, k)) >= st .and. nint(tree(2, k)) + nint(tree(3, k)) <= st + cnt
  end function inside

  logical function disjoint(ka, kb)
    integer, intent(in) :: ka, kb
    disjoint = nint(tree(2, ka)) + nint(tree(3, ka)) <= nint(tree(2, kb)) .or. &
               nint(tree(2, kb)) + nint(tree(3, kb)) <= nint(tree(2, ka))
  end function disjoint

  ! node indices by descending count (counting sort on log2(count))
  subroutine sort_nodes_by_count(order)
    integer, intent(out) :: order(:)
    integer :: cntb(0:40), k, p
    integer, allocatable :: b(:)
    allocate(b(nnode))
    do k = 1, nnode
      b(k) = 40 - min(40, max(0, exponent(tree(3, k))))
    end do
    cntb = 0
    do k = 1, nnode
      cntb(b(k)) = cntb(b(k)) + 1
    end do
    p = 0
    do k = 0, 40
      p = p + cntb(k); cntb(k) = p - cntb(k)
    end do
    do k = 1, nnode
      cntb(b(k)) = cntb(b(k)) + 1; order(cntb(b(k))) = k
    end do
  end subroutine sort_nodes_by_count

  ! ---------------------------------------------------------------- contacts and connectivity
  ! Calls back for every monomer j /= i whose centre lies within (r_i + r_max)(1 + tol) per axis box.
  subroutine check_contacts()
    type(grid_t) :: g
    integer :: j, deg, hist(0:MAXDEG), nnoexact, nisol, ncomp, maxcomp, ix0, ix1, iy0, iy1, iz0, iz1, a, b, c, m
    integer(i8) :: s, ncont, nov
    real(dp) :: cell, reach, dx, dy, dz, d, rs, rel, best, worstov, bestmax, ri
    integer, allocatable :: parent(:), csize(:)
    cell = 4.0_dp * rmaxrad
    call grid_init(g, cell, n)
    do i = 1, n
      call grid_insert(g, i, pos(1, i), pos(2, i), pos(3, i))
    end do
    call say('')
    call say('CONTACTS (all monomers; contact: d <= d_eq (1 + 1e-6), d_eq = r_i + r_j or the JKR ' // &
             'equilibrium distance)  grid built [' // tstr() // ']')
    hist = 0; ncont = 0; nov = 0; nnoexact = 0; nisol = 0; worstov = 0; bestmax = 0
    !$omp parallel do schedule(dynamic, 4096) reduction(+:hist, ncont, nov, nnoexact, nisol) &
    !$omp   reduction(max:worstov, bestmax) &
    !$omp   private(j, deg, ix0, ix1, iy0, iy1, iz0, iz1, a, b, c, s, dx, dy, dz, d, rs, rel, best, reach, ri)
    do i = 1, n
      ri = rr(i)
      reach = (ri + rmaxrad) * (1 + CONTACT_TOL)
      ix0 = int(floor((pos(1, i) - reach) / cell)); ix1 = int(floor((pos(1, i) + reach) / cell))
      iy0 = int(floor((pos(2, i) - reach) / cell)); iy1 = int(floor((pos(2, i) + reach) / cell))
      iz0 = int(floor((pos(3, i) - reach) / cell)); iz1 = int(floor((pos(3, i) + reach) / cell))
      deg = 0; best = huge(1.0_dp)
      do a = ix0, ix1
        do b = iy0, iy1
          do c = iz0, iz1
            s = grid_cell_slot(g, a, b, c)
            if (s == 0) cycle
            j = grid_head(g, s)
            do while (j /= 0)
              if (j /= i) then
                dx = pos(1, j) - pos(1, i); dy = pos(2, j) - pos(2, i); dz = pos(3, j) - pos(3, i)
                d = sqrt(dx * dx + dy * dy + dz * dz)
                rs = jkr_ceq(ri, rr(j))
                rel = (d - rs) / rs                    ! > 0 gap, < 0 overlap
                best = min(best, abs(rel))
                if (d <= rs * (1 + CONTACT_TOL)) deg = deg + 1
                if (rel < -EXACT_TOL) nov = nov + 1
                worstov = max(worstov, -rel)
              end if
              j = g%nxt(j)
            end do
          end do
        end do
      end do
      hist(min(deg, MAXDEG)) = hist(min(deg, MAXDEG)) + 1
      ncont = ncont + deg
      if (deg == 0) nisol = nisol + 1
      if (best > EXACT_TOL) nnoexact = nnoexact + 1
      if (best < huge(1.0_dp)) bestmax = max(bestmax, best)
    end do
    !$omp end parallel do
    call say('  overlapping pairs (> 1e-9 relative)       ' // i8str(nov / 2) // '   largest overlap ' // &
             estr(worstov) // merge('   OK  ', '   FAIL', nov == 0))
    call say('  monomers without an exact contact (1e-9)  ' // istr(nnoexact) // '   worst best-contact ' // &
             estr(bestmax) // merge('   OK  ', '   FAIL', nnoexact == 0 .or. n == 1))
    call say('  monomers without contact                  ' // istr(nisol) // merge('   OK  ', '   FAIL', nisol == 0 .or. n == 1))
    call say('  contacts per monomer ' // fstr(real(ncont, dp) / n) // '   (a tree of N monomers: 2 (N-1)/N = ' // &
             fstr(2.0_dp * (n - 1) / n) // '), contact pairs ' // i8str(ncont / 2) // ', loops ' // i8str(ncont / 2 - (n - 1)))
    call say('  coordination histogram (number of contacts: monomers)')
    do j = 0, MAXDEG
      if (hist(j) > 0) call say('    ' // pad(istr(j), 2) // merge('+', ' ', j == MAXDEG) // ': ' // istr(hist(j)) // &
                                '  (' // pct(100.0_dp * hist(j) / n) // ' %)')
    end do
    call say('  [' // tstr() // ']')

    ! connectivity: union-find over all contacts (serial)
    allocate(parent(n))
    do i = 1, n
      parent(i) = i
    end do
    do i = 1, n
      ri = rr(i)
      reach = (ri + rmaxrad) * (1 + CONTACT_TOL)
      ix0 = int(floor((pos(1, i) - reach) / cell)); ix1 = int(floor((pos(1, i) + reach) / cell))
      iy0 = int(floor((pos(2, i) - reach) / cell)); iy1 = int(floor((pos(2, i) + reach) / cell))
      iz0 = int(floor((pos(3, i) - reach) / cell)); iz1 = int(floor((pos(3, i) + reach) / cell))
      do a = ix0, ix1
        do b = iy0, iy1
          do c = iz0, iz1
            s = grid_cell_slot(g, a, b, c)
            if (s == 0) cycle
            j = grid_head(g, s)
            do while (j /= 0)
              if (j > i) then
                dx = pos(1, j) - pos(1, i); dy = pos(2, j) - pos(2, i); dz = pos(3, j) - pos(3, i)
                rs = jkr_ceq(ri, rr(j)) * (1 + CONTACT_TOL)
                if (dx * dx + dy * dy + dz * dz <= rs * rs) call unite(parent, i, j)
              end if
              j = g%nxt(j)
            end do
          end do
        end do
      end do
    end do
    call grid_free(g)
    ncomp = 0
    allocate(csize(n)); csize = 0
    do i = 1, n
      m = find(parent, i)
      if (m == i) ncomp = ncomp + 1
      csize(m) = csize(m) + 1
    end do
    maxcomp = maxval(csize)
    deallocate(csize, parent)
    call say('  connected components ' // istr(ncomp) // ', largest ' // istr(maxcomp) // ' monomers' // &
             merge('   OK  ', '   FAIL', ncomp == 1))
    call say('  [' // tstr() // ']')
  end subroutine check_contacts

  integer function find(parent, x) result(r)
    integer, intent(inout) :: parent(:)
    integer, intent(in) :: x
    r = x
    do while (parent(r) /= r)
      parent(r) = parent(parent(r))        ! path halving
      r = parent(r)
    end do
  end function find

  subroutine unite(parent, x, y)
    integer, intent(inout) :: parent(:)
    integer, intent(in) :: x, y
    integer :: rx, ry
    rx = find(parent, x); ry = find(parent, y)
    if (rx /= ry) parent(max(rx, ry)) = min(rx, ry)
  end subroutine unite

  ! ---------------------------------------------------------------- pair distances
  subroutine check_pairs()
    integer :: m, nl, nlog, nb, k, gi, ic, j, uc
    integer(i8) :: st
    integer, allocatable :: centres(:)
    real(dp), allocatable :: edges(:), hg(:, :), mg(:), selfg(:), invg(:), nr(:), nrg(:, :), ht(:, :), it(:)
    real(dp) :: cm(3), sqmax, rmax, wc, d, x(3), norm, selfw, sl, er, pre, rh, rh_err, perc, gm(3), lo, hi, rmw
    integer :: idx
    ! centres as fastfrac.measure: all for N <= 20000, else ~2e8/N, at least 200 (100 above 2e6)
    if (ncentres > 0) then
      m = min(n, ncentres)
    else if (n <= 20000) then
      m = n
    else
      m = int(min(real(n, dp), max(merge(200.0_dp, 100.0_dp, n <= 2000000), 2.0e8_dp / n)))
    end if
    ngroups = max(1, min(ngroups, m))
    allocate(centres(m))
    if (m == n) then
      centres = [(j, j = 1, n)]
    else
      st = seed
      call sample_distinct(st, n, m, centres)
    end if
    ! bins: linear (width 0.01) up to R_LIN, then 1000 per decade up to rmax
    gm = sum(pos, dim=2) / n
    sqmax = 0
    !$omp parallel do reduction(max:sqmax)
    do j = 1, n
      sqmax = max(sqmax, sum((pos(:, j) - gm) ** 2))
    end do
    !$omp end parallel do
    rmax = 2 * sqrt(sqmax) + 4
    nl = nint(R_LIN / DR_LIN + 0.5_dp)
    nlog = max(1, ceiling(LOG_PER_DECADE * log10(max(rmax, R_LIN * 1.01_dp) / R_LIN)))
    nb = nl + nlog
    allocate(edges(0:nb))
    edges(0) = 0
    do k = 1, nl
      edges(k) = (k - 0.5_dp) * DR_LIN
    end do
    do k = 1, nlog
      edges(nl + k) = R_LIN * 10.0_dp ** (real(k, dp) / LOG_PER_DECADE)
    end do
    allocate(hg(0:nb, ngroups), invg(ngroups)); hg = 0; invg = 0
    call say('')
    if (m == n) then
      call say('PAIR DISTANCES (all ' // istr(m) // ' monomers as centres, ' // istr(ngroups) // ' groups)')
    else
      call say('PAIR DISTANCES (' // istr(m) // ' random centres, ' // istr(ngroups) // ' groups)')
    end if
    ! per-thread histograms on the heap (an OpenMP array reduction would put them on the stack)
    !$omp parallel private(ic, gi, cm, wc, j, x, d, idx, ht, it)
    allocate(ht(0:nb, ngroups), it(ngroups)); ht = 0; it = 0
    !$omp do schedule(dynamic, 1)
    do ic = 1, m
      gi = mod(ic - 1, ngroups) + 1
      cm = pos(:, centres(ic)); wc = wt(centres(ic))
      do j = 1, n
        if (j == centres(ic)) cycle
        x = pos(:, j) - cm
        d = sqrt(x(1) * x(1) + x(2) * x(2) + x(3) * x(3))
        if (d < R_LIN) then
          idx = int(d / DR_LIN + 0.5_dp)
        else
          idx = min(nb, nl + int(LOG_PER_DECADE * log10(d / R_LIN)))
        end if
        if (mono) then
          ht(idx, gi) = ht(idx, gi) + 1
          if (d > 0) it(gi) = it(gi) + 1 / d
        else
          ht(idx, gi) = ht(idx, gi) + wc * wt(j)
        end if
      end do
    end do
    !$omp end do
    !$omp critical
    hg = hg + ht; invg = invg + it
    !$omp end critical
    deallocate(ht, it)
    !$omp end parallel
    allocate(mg(ngroups), selfg(ngroups))
    mg = 0; selfg = 0
    do ic = 1, m
      gi = mod(ic - 1, ngroups) + 1
      wc = wt(centres(ic))
      mg(gi) = mg(gi) + wc; selfg(gi) = selfg(gi) + wc * wc
    end do
    norm = sum(mg); selfw = sum(selfg) / norm
    selfg = selfg / max(mg, 1.0e-300_dp)
    ! <N(r)> at the upper bin edges, all centres and per group
    allocate(nr(nb), nrg(nb, ngroups))
    nr(1) = sum(hg(0, :)); nrg(1, :) = hg(0, :)
    do k = 2, nb
      nr(k) = nr(k - 1) + sum(hg(k - 1, :)); nrg(k, :) = nrg(k - 1, :) + hg(k - 1, :)
    end do
    nr = selfw + nr / norm
    do gi = 1, ngroups
      nrg(:, gi) = selfg(gi) + nrg(:, gi) / max(mg(gi), 1.0e-300_dp)
    end do
    ! window from 3 mass-weighted mean radii (1 for equal monomers), as fastfrac.measure
    rmw = 1.0_dp
    if (.not. mono) rmw = sum(rad ** 4) / sum(rad ** 3)
    call mr_fit(edges(1:nb), nr, nrg, 3.0_dp * rmw, 0.7_dp * rg, sl, er, pre)
    call say('  mass-radius slope (' // fstr0(3.0_dp * rmw) // ' .. 0.7 R_g = ' // fstr0(0.7_dp * rg) // ')  D_f = ' // &
             fstr(sl) // ' +- ' // estr(er) // '   (target ' // fstr(df) // ', fastfrac.measure recovers D_f within ~0.05)')
    call say('  mass-radius prefactor ' // fstr(pre))
    call say('  local slopes per decade:')
    lo = 3.0_dp * rmw
    do while (lo < 0.7_dp * rg)
      hi = min(10.0_dp ** (floor(log10(lo) + 1.0e-9_dp) + 1), 0.7_dp * rg)
      if (hi > 1.5_dp * lo) then
        call mr_fit(edges(1:nb), nr, nrg, lo, hi, sl, er, pre)
        call say('    ' // pad(fstr0(lo), 9) // ' .. ' // pad(fstr0(hi), 9) // '   slope ' // fstr(sl) // ' +- ' // estr(er))
      end if
      lo = hi
    end do
    if (mono) then
      perc = sum(invg) / m
      rh = 1 / (1.0_dp / n + perc / n)
      rh_err = 0
      if (m < n .and. ngroups > 1) rh_err = rh * rh * stdev(invg / mg) / sqrt(real(ngroups, dp)) / n
      call say('  hydrodynamic radius (Kirkwood) R_h = ' // fstr(rh) // ' +- ' // estr(rh_err) // ',  R_h/R_g = ' // fstr(rh / rg))
    end if
    open(newunit=uc, file=trim(rundir) // '/check/mass_radius.csv', status='replace', action='write')
    write(uc, '(a)') 'r,n_mean'
    do k = 1, nb
      if (edges(k) >= 1.0_dp .and. (edges(k) >= R_LIN .or. mod(k, 10) == 0)) &
        write(uc, '(es24.16,",",es24.16)') edges(k), nr(k)
    end do
    close(uc)
    call say('  [' // tstr() // ']')
  end subroutine check_pairs

  ! slope of log N(r) vs log r on 40 log-spaced points in [r0, r1] (linear interpolation as
  ! numpy.interp), error = standard error of the group slopes
  subroutine mr_fit(r, nr, nrg, r0, r1, slope, err, pref)
    real(dp), intent(in) :: r(:), nr(:), nrg(:, :), r0, r1
    real(dp), intent(out) :: slope, err, pref
    integer, parameter :: NP = 40
    real(dp) :: xs(NP), ys(NP), gs(size(nrg, 2)), b
    integer :: k, gi
    do k = 1, NP
      xs(k) = log(r0 * (r1 / r0) ** (real(k - 1, dp) / (NP - 1)))
    end do
    do k = 1, NP
      ys(k) = log(interp(exp(xs(k)), r, nr))
    end do
    call linfit(xs, ys, slope, b)
    pref = exp(b)
    do gi = 1, size(nrg, 2)
      do k = 1, NP
        ys(k) = log(interp(exp(xs(k)), r, nrg(:, gi)))
      end do
      call linfit(xs, ys, gs(gi), b)
    end do
    err = 0
    if (size(gs) > 1) err = stdev(gs) / sqrt(real(size(gs), dp))
  end subroutine mr_fit

  real(dp) function interp(x, xp, fp)
    real(dp), intent(in) :: x, xp(:), fp(:)
    integer :: lo, hi, mid
    if (x <= xp(1)) then
      interp = fp(1); return
    end if
    if (x >= xp(size(xp))) then
      interp = fp(size(xp)); return
    end if
    lo = 1; hi = size(xp)
    do while (hi - lo > 1)
      mid = (lo + hi) / 2
      if (xp(mid) <= x) then
        lo = mid
      else
        hi = mid
      end if
    end do
    interp = fp(lo) + (fp(hi) - fp(lo)) * (x - xp(lo)) / (xp(hi) - xp(lo))
  end function interp

  subroutine linfit(x, y, a, b)
    real(dp), intent(in) :: x(:), y(:)
    real(dp), intent(out) :: a, b
    real(dp) :: mx, my
    mx = sum(x) / size(x); my = sum(y) / size(y)
    a = sum((x - mx) * (y - my)) / sum((x - mx) ** 2)
    b = my - a * mx
  end subroutine linfit

  real(dp) function stdev(v)
    real(dp), intent(in) :: v(:)
    stdev = sqrt(sum((v - sum(v) / size(v)) ** 2) / (size(v) - 1))
  end function stdev

  ! m distinct indices in 1..nn, sorted (m << nn)
  subroutine sample_distinct(st, nn, m, out)
    integer(i8), intent(in) :: st
    integer, intent(in) :: nn, m
    integer, intent(out) :: out(:)
    integer :: have, k, j
    integer, allocatable :: buf(:)
    type(rng_t) :: g
    call rng_seed(g, merge(st, 7_i8, iand(st, 4294967295_i8) /= 0))
    allocate(buf(2 * m + 16))
    have = 0
    do while (have < m)
      do k = have + 1, size(buf)
        buf(k) = min(nn, 1 + int(rng_next(g) * nn))
      end do
      call isort(buf)
      j = 1                               ! unique
      do k = 2, size(buf)
        if (buf(k) /= buf(j)) then
          j = j + 1; buf(j) = buf(k)
        end if
      end do
      have = j
    end do
    ! keep a random subset of m (drop surplus at random positions)
    do while (have > m)
      k = min(have, 1 + int(rng_next(g) * have))
      buf(k:have - 1) = buf(k + 1:have); have = have - 1
    end do
    out = buf(1:m)
  end subroutine sample_distinct

  subroutine isort(v)          ! insertion sort is fine for a few thousand centres; shell sort to be safe
    integer, intent(inout) :: v(:)
    integer :: gap, k, j, t
    gap = size(v) / 2
    do while (gap > 0)
      do k = gap + 1, size(v)
        t = v(k); j = k
        do while (j > gap)
          if (v(j - gap) <= t) exit
          v(j) = v(j - gap); j = j - gap
        end do
        v(j) = t
      end do
      gap = gap / 2
    end do
  end subroutine isort

end program fastfrac_check
