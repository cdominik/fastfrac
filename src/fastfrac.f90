! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Command-line program: build one fractal aggregate and write a run directory.
!
!   fastfrac --method=pc --n=10000 --df=1.8 --seed=7 --out=run1
!
! Run directory:  run.txt (parameters and results, "key = value"),
!                 pos.npy (N x 3 float64), rad.npy (N float64),
!                 coords.txt (index radius x y z) for small N or with --text=yes.
! stdout: "PROGRESS done total | text" and "STAGE text" lines while building, then a summary.
program fastfrac
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use ff_kinds, only: dp, i8, FF_VERSION
  use ff_law, only: kf_auto, kf_window
  use ff_pc, only: pc_t, pc_init, pc_extend, pc_rg2, pc_fit_df, pc_moments, pc_default_group, pc_default_spread
  use ff_cca, only: ratio_nbmin_poly, cca_result_t, cca_generate, cca_generate_ratio, CCA_MAX_DF
  use ff_io
  use ff_jkr, only: jkr_set
  use ff_progress, only: prog_on, prog_stage
  use ff_buildinfo, only: FF_BUILD
  use ff_rng, only: rng_t, rng_seed, rng_next
  use ff_fdlibm, only: fd_log, fd_cos, fd_pow
  !$ use omp_lib, only: omp_get_max_threads
  implicit none

  character(len=16) :: method = 'cca', method_used
  integer :: n = 1000, ns = 0, attempts = 0
  real(dp) :: ratio = -1.0_dp          ! > 0: size-ratio variant of cluster-cluster (experimental)
  logical :: ratio_auto = .false.      ! --ratio=auto: largest working x of XLADDER
  logical :: ratio_predict = .false.   ! (unused; --ratio=predict is now the schedule)
  logical :: ratio_sched = .false.     ! --ratio=schedule (default above Df 2.3): x = xsched(Df)
  ! Size-ratio schedule: log10 x = -XS_K (Df - 2.3)^XS_P above Df 2.3 (smooth in Df, the same
  ! for every N; below the largest working x measured at N 1e4-1e6, with margin for 1e7: the
  ! largest x drops steeply between Df 2.45 and 2.5, 0.3 -> 0.05 at N 1e6).
  ! Below XS_MIN the pieces are a few monomers: particle-cluster (the limit x -> 0) is used.
  real(dp), parameter :: XS_K = 8.0_dp, XS_P = 1.0_dp, XS_MIN = 1.0e-4_dp
  real(dp), parameter :: XLADDER(13) = [1.0_dp, 0.5_dp, 0.3_dp, 0.2_dp, 0.1_dp, 0.05_dp, 0.03_dp, 0.02_dp, &
                                        0.01_dp, 0.005_dp, 0.003_dp, 0.002_dp, 0.001_dp]
  real(dp) :: df = 1.8_dp, kf = 0.0_dp
  character(len=16) :: method_arg = ''
  real(dp) :: sigma_g = 1.0_dp          ! geometric standard deviation of the radii (> 1: polydisperse)
  ! JKR equilibrium overlap of an equal pair of unit-radius grains (ff_jkr): every contact is
  ! constructed at d_eq = r_i + r_j - d0 (2 R)^(1/3), so a JKR contact law sees a force-free
  ! aggregate. 0 (default) = exact point contacts, bit-identical to the pre-JKR code.
  ! Given directly (--jkr-d0) or computed from material data (--jkr-material=GAMMA:E:NU:AU,
  ! gamma in erg/cm^2 = mJ/m^2, E in GPa, a_u in um): the material is then recorded in run.txt,
  ! so a downstream mechanics code can check which physical radius the geometry is tuned to.
  real(dp) :: jkr_d0 = 0.0_dp
  real(dp) :: jkr_gamma = 0.0_dp, jkr_E = 0.0_dp, jkr_nu = 0.0_dp, jkr_au = 0.0_dp
  logical :: jkr_d0_set = .false., jkr_mat_set = .false.
  logical :: kf_query = .false.         ! --kf-window: print the workable k_f range and stop
  logical :: kf_outside = .false.       ! polydisperse k_f outside the workable range
  real(dp) :: klo = 0.0_dp, khi = 0.0_dp
  logical :: kf_is_auto = .true.
  integer(i8) :: seed = 1
  character(len=512) :: outdir = 'fastfrac_run'
  character(len=8) :: text_mode = 'auto'
  logical :: raw = .false., quiet = .false., force_cca = .false., adaptive = .false.
  integer, parameter :: TEXT_AUTO_MAX = 100000

  integer :: nthreads, nb, k, ndone, ub
  integer(i8) :: seed_hi = -1
  character(len=200) :: line
  character(len=200), allocatable :: lines(:)
  character(len=600) :: sdir
  logical :: ok

  call parse_args()
  if (jkr_d0_set .and. jkr_mat_set) &
    call fail('give either --jkr-d0 or --jkr-material, not both')
  if (jkr_mat_set) then
    ! d0 = (3/2)^(1/3) (pi gamma / (E* a_u))^(2/3), E* = E / (2 (1 - nu^2));
    ! SI inside, fd_pow for the roots: d0 feeds the geometry and must be
    ! bit-identical across platforms like everything else
    jkr_d0 = fd_pow(1.5_dp, 1.0_dp / 3.0_dp) &
             * fd_pow(3.141592653589793_dp * (jkr_gamma * 1.0e-3_dp) &
                      / ((jkr_E * 1.0e9_dp / (2.0_dp * (1.0_dp - jkr_nu ** 2))) * (jkr_au * 1.0e-6_dp)), &
                      2.0_dp / 3.0_dp)
    if (jkr_d0 > 0.2_dp) then
      write(line, '(a,es10.3,a)') '--jkr-material gives d0 = ', jkr_d0, &
           ' > 0.2: adhesion too strong for the JKR small-overlap regime (larger a_u or stiffer material?)'
      call fail(trim(line))
    end if
  end if
  call jkr_set(jkr_d0)                 ! run-wide: builders, overlap tests and checks read it

  method_arg = method

  if (kf_is_auto) kf = kf_auto(df)
  ! Polydisperse: k_f must lie in a workable window (docs/manual.md, 3.4). Automatic k_f only
  ! where the monodisperse value lies inside it with a margin; else --kf is required.
  call kf_window(df, max(sigma_g, 1.0_dp), klo, khi, pc=(trim(method) == 'pc' .or. df >= 2.8_dp))  ! >= 2.8: pc used
  if (sigma_g <= 1.0_dp .and. .not. kf_query .and. .not. kf_is_auto) kf_outside = kf < klo .or. kf > khi
  if (sigma_g > 1.0_dp .or. kf_query) then
    if (kf_query) then
      write(*, '(a,f8.4,a,f8.4,a,f8.4,a,a)') 'kf_lo ', klo, '  kf_hi ', khi, '  kf_auto ', kf_auto(df), &
           '  auto_ok ', merge('yes', 'no ', kf_auto(df) >= 1.15_dp * klo .and. kf_auto(df) <= khi / 1.15_dp)
      stop
    end if
    if (kf_is_auto) then
      if (kf < 1.15_dp * klo .or. kf > khi / 1.15_dp) then
        write(line, '(a,f5.2,a,f5.2,a,f5.2,a,f5.2,a)') 'polydisperse (sigma_g ', sigma_g, ', Df ', df, &
             '): give --kf; workable range about ', klo, ' - ', khi, ' (docs/manual.md, section 3.4)'
        call fail(trim(line))
      end if
    else if (kf < klo .or. kf > khi) then
      kf_outside = .true.
    end if
  end if
  if (.not. (df >= 1.0_dp .and. df <= 3.0_dp)) call fail('--df must be between 1 and 3')
  if (.not. (kf > 0.0_dp)) call fail('--kf must be positive')
  if (n < 1) call fail('--n must be at least 1')
  if (trim(method) /= 'pc' .and. trim(method) /= 'cca') call fail('--method must be cca or pc')
  if (.not. (sigma_g >= 1.0_dp)) call fail('--sigma-g must be >= 1')
  if (sigma_g > 1.0_dp .and. adaptive) call fail('--adaptive is monodisperse only')

  ! Cluster-cluster cannot reach compact structures; above CCA_MAX_DF use particle-cluster.
  ! Above CCA_MAX_DF plain cluster-cluster cannot meet the law. Default there: the size-ratio
  ! variant with the largest x that keeps every merge exact (particle-cluster only if none).
  ! --force-cca keeps equal-size merges above 2.3.
  method_used = method
  if (trim(method) == 'cca' .and. df > CCA_MAX_DF .and. .not. (force_cca .or. adaptive) &
      .and. ratio <= 0) ratio_sched = .true.

  nthreads = 1
  !$ nthreads = omp_get_max_threads()

  if (seed_hi < 0) then
    call run_one(seed, trim(outdir), .not. quiet, nthreads, line, .true.)
  else
    ! Batch: one aggregate per thread (inner parallelism off), each in its own directory.
    call make_dir(outdir, ok)
    if (.not. ok) call fail('cannot create directory ' // trim(outdir))
    nb = int(seed_hi - seed + 1)
    allocate(lines(nb))
    do k = 1, nb
      write(sdir, '(a,a,i0)') trim(outdir), '/seed_', seed + k - 1
      call make_dir(trim(sdir), ok)
      if (.not. ok) call fail('cannot create directory ' // trim(sdir))
    end do
    ndone = 0
    !$omp parallel do schedule(dynamic, 1) private(k, sdir)
    do k = 1, nb
      write(sdir, '(a,a,i0)') trim(outdir), '/seed_', seed + k - 1
      call run_one(seed + k - 1, trim(sdir), .false., 1, lines(k), .false.)
      !$omp critical (ff_progress)
      ndone = ndone + 1
      if (.not. quiet) then
        write(output_unit, '(a,i0,1x,i0,a,i0,a,i0)') 'PROGRESS ', ndone, nb, ' | aggregates ', ndone, ' / ', nb
        flush(output_unit)
      end if
      !$omp end critical (ff_progress)
    end do
    !$omp end parallel do
    open(newunit=ub, file=trim(outdir) // '/batch.txt', status='replace', action='write')
    write(ub, '(a)') '# fastfrac batch: method ' // trim(method_used) // ', one run directory per seed (seed_<seed>)'
    write(ub, '(a,i0,a,f8.4,a,f8.4)') '# n = ', n, '  df = ', df, '  kf = ', kf
    write(ub, '(a)') '#       seed              rg       law_ratio    df_fit     exact   seconds'
    do k = 1, nb
      write(ub, '(a)') trim(lines(k))
    end do
    close(ub)
    if (.not. quiet) write(output_unit, '(a,i0,a)') 'DONE batch of ', nb, ' aggregates -> ' // trim(outdir) // '/batch.txt'
  end if


contains

  ! Build one aggregate with seed sd and write it to directory dir; line: summary.
  ! Log-normal radii with geometric mean 1 and geometric standard deviation sigma, truncated
  ! to |ln r| <= 2 ln sigma (as FracVAL), in random order (no size segregation). Box-Muller
  ! with fdlibm log/cos/pow: identical on every platform. Own random stream from the seed.
  subroutine make_radii(n, sigma, sd, r)
    integer, intent(in) :: n
    real(dp), intent(in) :: sigma
    integer(i8), intent(in) :: sd
    real(dp), allocatable, intent(out) :: r(:)
    type(rng_t) :: rr
    integer(i8) :: s
    integer :: i
    real(dp) :: u1, u2, z
    allocate(r(n))
    s = iand(iand(ieor(sd, 1540483477_i8), 2147483647_i8) * 2654435761_i8 + 12345_i8, 4294967295_i8)
    if (s == 0) s = 7
    call rng_seed(rr, s)
    do i = 1, n
      do
        u1 = 1.0_dp - rng_next(rr)                   ! (0, 1]
        u2 = rng_next(rr)
        z = sqrt(-2.0_dp * fd_log(u1)) * fd_cos(2.0_dp * 3.141592653589793_dp * u2)
        if (abs(z) <= 2.0_dp) exit
      end do
      r(i) = fd_pow(sigma, z)
    end do
  end subroutine make_radii

  subroutine move_result(src, dst)
    type(cca_result_t), intent(inout) :: src
    type(cca_result_t), intent(inout) :: dst
    dst = src
    if (allocated(src%pos)) deallocate(src%pos)
    if (allocated(src%tree)) deallocate(src%tree)
  end subroutine move_result

  ! one strict trial with size ratio x; records it in trials
  subroutine ratio_trial_x(x, failed_out, sd, verbose, every, cr, trials, radii)
    real(dp), intent(in) :: x
    integer, intent(in) :: every
    logical, intent(out) :: failed_out
    integer(i8), intent(in) :: sd
    logical, intent(in) :: verbose
    type(cca_result_t), intent(inout) :: cr
    character(len=*), intent(inout) :: trials
    real(dp), intent(in), optional :: radii(:)
    character(len=200) :: t, ts
    integer(i8) :: c0, c1, cr8
    if (verbose) then
      write(t, '(a,es9.3)') 'size ratio x = ', x
      call prog_on(.true.); call prog_stage(trim(t))
    end if
    call system_clock(c0, cr8)
    call cca_generate_ratio(n, df, kf, sd, ns, x, cr, every, attempts, strict=.true., failed=failed_out, radii=radii)
    call system_clock(c1)
    write(t, '(es9.3)') x
    write(ts, '(f0.1)') real(c1 - c0, dp) / real(cr8, dp)
    trials = trim(trials) // ' ' // trim(adjustl(t)) // trim(merge(':fail', ':ok  ', failed_out)) // '(' // trim(ts) // 's)'
  end subroutine ratio_trial_x

  ! one strict trial with rung i of the ladder; records it in trials
  subroutine ratio_trial_impl(i, failed_out, sd, verbose, every, cr, trials, radii)
    integer, intent(in) :: i, every
    logical, intent(out) :: failed_out
    integer(i8), intent(in) :: sd
    logical, intent(in) :: verbose
    type(cca_result_t), intent(inout) :: cr
    character(len=*), intent(inout) :: trials
    real(dp), intent(in), optional :: radii(:)
    character(len=200) :: t, ts
    integer(i8) :: c0, c1, cr8
    if (verbose) then
      write(t, '(a,f6.3)') 'trying size ratio x = ', XLADDER(i)
      call prog_on(.true.); call prog_stage(trim(t))
    end if
    call system_clock(c0, cr8)
    call cca_generate_ratio(n, df, kf, sd, ns, XLADDER(i), cr, every, attempts, strict=.true., failed=failed_out, &
                            radii=radii)
    call system_clock(c1)
    write(t, '(f6.3)') XLADDER(i)
    write(ts, '(f0.1)') real(c1 - c0, dp) / real(cr8, dp)
    trials = trim(trials) // ' ' // trim(adjustl(t)) // trim(merge(':fail', ':ok  ', failed_out)) // '(' // trim(ts) // 's)'
  end subroutine ratio_trial_impl

  subroutine run_one(sd, dir, verbose, nthr_run, line, mkdir)
    integer(i8), intent(in) :: sd
    character(len=*), intent(in) :: dir
    logical, intent(in) :: verbose
    integer, intent(in) :: nthr_run
    character(len=*), intent(out) :: line
    logical, intent(in) :: mkdir          ! create dir (not in parallel batches: done beforehand)
    type(pc_t) :: g
    type(cca_result_t) :: cr
    type(kv_t) :: kv
    logical :: ccares
    integer :: nact
    real(dp), allocatable :: pos(:, :), rad(:)
    real(dp) :: com(3), cov(3, 3), rg, dffit, kffit, secs, exactfrac
    integer(i8) :: t0, t1, rate
    integer :: every, i, ntrial, ip
    real(dp) :: lp, xs
    real(dp), allocatable :: rads(:)
    real(dp) :: rgfv, rgfi, mr2, msum, lsum, l2sum
    character(len=300) :: wtxt
    type(cca_result_t) :: crk
    logical :: ok, fitok, want_text, bad, auto_pc, pcres
    real(dp) :: xused
    character(len=400) :: trials
    every = 0
    if (verbose) every = max(1, n / 100)

    call system_clock(t0, rate)
    auto_pc = .false.; xused = -1.0_dp; ntrial = 0; trials = ''
    if (sigma_g > 1.0_dp) call make_radii(n, sigma_g, sd, rads)
    if (trim(method_used) == 'pc' .and. sigma_g > 1.0_dp) then
      call pc_init(g, df, kf, sd, n, radii=rads)
      call pc_extend(g, n, every)
    else if (trim(method_used) == 'pc') then
      call pc_init(g, df, kf, sd, n)
      call pc_extend(g, n, every)
    else
      if (ratio_sched) then
        ! Scheduled size ratio; halved if a merge cannot meet the exact Gamma (safety net,
        ! recorded in ratio_trials); particle-cluster below XS_MIN.
        xused = -1.0_dp; ntrial = 0; trials = ''
        xs = 1.0_dp
        if (df > 2.3_dp) xs = 10.0_dp ** (-XS_K * (df - 2.3_dp) ** XS_P)
        if (xs >= XS_MIN) then
          do i = 0, 6
            ntrial = ntrial + 1
            call ratio_trial_x(xs / 2.0_dp ** i, bad, sd, verbose, every, cr, trials, rads)
            if (.not. bad) then
              xused = xs / 2.0_dp ** i; exit
            end if
          end do
        end if
        if (xused < 0) then
          auto_pc = .true.
          if (allocated(rads)) then
            call pc_init(g, df, kf, sd, n, radii=rads)
          else
            call pc_init(g, df, kf, sd, n)
          end if
          call pc_extend(g, n, every)
        end if
      else if (ratio_auto) then
        ! largest x of the ladder at which every merge meets the exact Gamma (deterministic:
        ! the successful trial is the result); none: particle-cluster
        ! Start at the rung predicted from Df and N (fit to measured largest ratios); if it
        ! works, go up until one fails, else down until one works. Result: the largest working
        ! rung (assumes the working ratios form a contiguous range, as measured).
        xused = -1.0_dp; ntrial = 0; trials = ''
        ! Top-down from two rungs above the predicted one (fit to the measured largest ratios):
        ! failing trials stop early and are cheap, a working trial is a full build, so the first
        ! working rung is the result. If the start rung already works, go up until one fails.
        lp = -5.0_dp * (df - 2.3_dp) - 0.15_dp * max(0.0_dp, log10(real(n, dp) / 1.0e4_dp))
        ip = max(1, minloc(abs(log10(XLADDER) - lp), 1) - 2)
        ! predict: one rung below the fitted value, no proof that it is the largest (one build)
        if (ratio_predict) ip = min(size(XLADDER), minloc(abs(log10(XLADDER) - lp), 1) + 1)
        do i = ip, size(XLADDER)
          ntrial = ntrial + 1
          call ratio_trial_impl(i, bad, sd, verbose, every, cr, trials, rads)
          if (.not. bad) then
            crk = cr; xused = XLADDER(i); exit
          end if
        end do
        if (xused > 0 .and. xused == XLADDER(ip) .and. ip > 1 .and. .not. ratio_predict) then
          do i = ip - 1, 1, -1
            ntrial = ntrial + 1
            call ratio_trial_impl(i, bad, sd, verbose, every, cr, trials, rads)
            if (bad) exit
            crk = cr; xused = XLADDER(i)
          end do
        end if
        if (xused > 0) call move_result(crk, cr)
        if (xused < 0) then
          auto_pc = .true.
          if (allocated(rads)) then
            call pc_init(g, df, kf, sd, n, radii=rads)
          else
            call pc_init(g, df, kf, sd, n)
          end if
          call pc_extend(g, n, every)
        end if
      else if (ratio > 0) then
        call cca_generate_ratio(n, df, kf, sd, ns, ratio, cr, every, attempts, radii=rads)
      else
        call cca_generate(n, df, kf, sd, ns, cr, every, attempts, adaptive, radii=rads)
      end if
    end if
    call system_clock(t1)
    secs = real(t1 - t0, dp) / real(rate, dp)

    pcres = trim(method_used) == 'pc' .or. auto_pc       ! particle-cluster result
    ccares = .not. pcres                                 ! cluster-cluster result
    nact = n
    allocate(pos(3, nact), rad(nact))
    rad = 1.0_dp
    if (pcres .and. sigma_g > 1.0_dp) rad = g%rad(1:n)
    if (pcres) then
      call pc_moments(g, n, com, cov)
      rg = sqrt(pc_rg2(g, n))
      call pc_fit_df(g, n, dffit, kffit, fitok)
      exactfrac = real(g%nexact, dp) / real(max(1, n - 1), dp)
      pos = g%pos(:, 1:n)
      if (.not. raw) then
        do i = 1, n
          pos(:, i) = pos(:, i) - com
        end do
      end if
    else
      pos = cr%pos
      if (allocated(cr%rad)) rad = cr%rad
      com = 0.0_dp
      rg = cr%rg
      dffit = cr%dffit; kffit = cr%kffit; fitok = cr%fitok
      exactfrac = real(cr%nexactmerge, dp) / real(max(1, cr%nmerge), dp)
    end if

    ! run.txt
    call kv_add(kv, 'program', 'fastfrac ' // FF_VERSION)
    call kv_add(kv, 'build', FF_BUILD)
    if (auto_pc) then
      call kv_add(kv, 'method', 'pc')
    else
      call kv_add(kv, 'method', trim(method_used))
    end if
    call kv_add(kv, 'method_requested', trim(method_arg))
    call kv_add(kv, 'n', nact)
    call kv_add(kv, 'seed', trim(i8str(sd)))
    ! the exact command that recreates this run (a batch member gets its own line)
    call kv_add(kv, 'command', trim(repro_command(sd, dir)))
    call kv_add(kv, 'jkr_d0', jkr_d0)
    if (jkr_d0 > 0.0_dp) &
      call kv_add(kv, 'jkr_d0_note', 'JKR equilibrium overlap of an equal unit-radius pair: every contact ' // &
                  'sits at d_eq = r_i + r_j - jkr_d0 (2 r_i r_j / (r_i + r_j))^(1/3), force-free under a ' // &
                  'JKR contact law; 0 = exact point contacts')
    if (jkr_mat_set) then
      write(wtxt, '(a,g0.6,a,g0.6,a,g0.6,a)') 'gamma = ', jkr_gamma, ' erg/cm^2, E = ', jkr_E, &
           ' GPa, nu = ', jkr_nu, ' (identical grains, E* = E / (2 (1 - nu^2)))'
      call kv_add(kv, 'jkr_material', trim(wtxt))
      call kv_add(kv, 'jkr_au_um', jkr_au)
      call kv_add(kv, 'jkr_au_note', 'the intended physical radius of one code unit: the geometry is ' // &
                  'force-free for this material at this monomer radius; at another radius a, contacts ' // &
                  'start displaced by the factor (a / a_u)^(2/3) (fastfrac.units.jkr_radius)')
    end if
    call kv_add(kv, 'df', df)
    call kv_add(kv, 'kf', kf)
    call kv_add(kv, 'kf_mode', merge('auto ', 'fixed', kf_is_auto))
    call kv_add(kv, 'sigma_g', sigma_g)
    if (sigma_g > 1.0_dp) then
      ! radii: log-normal, geometric mean 1 (= r_p,geo, the length unit), truncated to
      ! [1/sigma^2, sigma^2]; masses ~ r^3. R_g = mass-weighted R_g of the centres (option C);
      ! also R_g as defined by FracVAL (+ 3/5 r^2 per particle) and by Filippov (+ r^2).
      msum = sum(rad ** 3); mr2 = sum(rad ** 5) / msum
      lsum = sum(log(rad)) / n; l2sum = sqrt(max(0.0_dp, sum((log(rad) - lsum) ** 2) / n))
      rgfv = sqrt(rg * rg + 0.6_dp * mr2); rgfi = sqrt(rg * rg + mr2)
      call kv_add(kv, 'radii', 'log-normal, geometric mean 1 (length unit), truncated to [1/sigma_g^2, sigma_g^2]')
      call kv_add(kv, 'rg_definition', 'mass-weighted, centres (masses ~ r^3); law in count form')
      call kv_add(kv, 'rp_geo_sample', exp(lsum))
      call kv_add(kv, 'sigma_g_sample', exp(l2sum))
      call kv_add(kv, 'rg_fracval', rgfv)
      call kv_add(kv, 'kf_fracval', real(n, dp) / rgfv ** df)
      call kv_add(kv, 'rg_filippov', rgfi)
      call kv_add(kv, 'kf_filippov', real(n, dp) / rgfi ** df)
      write(wtxt, '(f5.2,a,f5.2)') klo, ' - ', khi
      call kv_add(kv, 'kf_workable', trim(adjustl(wtxt)))
      if (kf_outside .or. exactfrac < 0.98_dp) then
        write(wtxt, '(a,f5.1,a,f5.2,a,f5.2,a)') 'only ', 100 * exactfrac, &
             ' % of the merges/placements exact: subclusters deviate from the law; workable k_f about ', &
             klo, ' - ', khi
        call kv_add(kv, 'warning', trim(wtxt))
        if (verbose) write(output_unit, '(a)') '  warning: ' // trim(wtxt)
      end if
    else if (kf_outside) then                     ! equal monomers: k_f outside the measured range
      write(wtxt, '(a,f5.2,a,f5.2,a,f5.1,a)') 'k_f outside the measured workable range (about ', klo, ' - ', &
           khi, '); ', 100 * exactfrac, ' % of the merges/placements exact'
      call kv_add(kv, 'warning', trim(wtxt))
      if (verbose) write(output_unit, '(a)') '  warning: ' // trim(wtxt)
    else if (exactfrac < 0.98_dp .or. abs(real(n, dp) / (kf * rg ** df) - 1.0_dp) > 1.0e-6_dp) then
      ! equal monomers, k_f in range, but the result is not exact (e.g. a fixed size ratio too large)
      write(wtxt, '(a,f9.6,a,f5.1,a)') 'law not exact: N/(kf Rg^Df) = ', real(n, dp) / (kf * rg ** df), '; ', &
           100 * exactfrac, ' % of the merges/placements exact'
      if (ratio > 0.0_dp .and. .not. ratio_sched) &
           wtxt = trim(wtxt) // ' (fixed size ratio too large? try a smaller --ratio or the schedule)'
      call kv_add(kv, 'warning', trim(wtxt))
      if (verbose) write(output_unit, '(a)') '  warning: ' // trim(wtxt)
    end if
    if (ratio_sched) then
      call kv_add(kv, 'ratio_mode', 'schedule: log10 x = -8 (Df - 2.3) (same for every N; halved if a ' // &
                  'merge cannot meet the exact Gamma; particle-cluster below x = 1e-4)')
      call kv_add(kv, 'ratio_trials', trim(adjustl(trials)))
      if (xused > 0) then
        call kv_add(kv, 'ratio', xused)
      else
        call kv_add(kv, 'note', 'scheduled size ratio below 1e-4 (or failing): particle-cluster used')
      end if
    else if (ratio_auto) then
      call kv_add(kv, 'ratio_mode', 'auto: largest x of the ladder with all merges exact ' // &
                  '(top-down from 2 rungs above the predicted one)')
      call kv_add(kv, 'ratio_trials', trim(adjustl(trials)))
      if (xused > 0) then
        call kv_add(kv, 'ratio', xused)
      else
        call kv_add(kv, 'note', 'no size ratio down to 0.001 keeps all merges exact: particle-cluster used')
      end if
    else if (ratio > 0 .and. .not. ratio_sched) then
      call kv_add(kv, 'ratio', ratio)
    end if
    if (ccares) then
      call kv_add(kv, 'ns', cr%ns)
      call kv_add(kv, 'ns_mode', merge('auto ', 'fixed', ns <= 0))
    if (pc_default_group > 1) then
      call kv_add(kv, 'pc_group', pc_default_group)
      call kv_add(kv, 'pc_spread', pc_default_spread)
    end if
    if (adaptive) then
      call kv_add(kv, 'adaptive', 'yes')
      call kv_add(kv, 'decompositions', cr%ndecomp)
      call kv_add(kv, 'single_monomer_additions', cr%ngrown)
    end if
      if (attempts <= 0) then
        call kv_add(kv, 'attempts', 'auto: max(5000, N_A + N_B, 20 min(N_A, N_B))')
      else
        call kv_add(kv, 'attempts', attempts)
      end if
      call kv_add(kv, 'subclusters', cr%nsub)
      call kv_add(kv, 'merges', cr%nmerge)
      call kv_add(kv, 'exact_merges', cr%nexactmerge)
      call kv_add(kv, 'ballistic_merges', cr%nballistic)
    end if
    call kv_add(kv, 'frame', merge('raw     ', 'centred ', raw .and. pcres))
    call kv_add(kv, 'com_raw_x', com(1))
    call kv_add(kv, 'com_raw_y', com(2))
    call kv_add(kv, 'com_raw_z', com(3))
    call kv_add(kv, 'rg', rg)
    call kv_add(kv, 'law_ratio', real(n, dp) / (kf * rg ** df))
    if (fitok) then
      call kv_add(kv, 'df_fit', dffit)
      call kv_add(kv, 'kf_fit', kffit)
    end if
    call kv_add(kv, 'exact_fraction', exactfrac)
    call kv_add(kv, 'build_seconds', secs)
    call kv_add(kv, 'threads', nthr_run)
    call kv_add(kv, 'pos_file', 'pos.npy')
    call kv_add(kv, 'rad_file', 'rad.npy')
    if (ccares) then
      call kv_add(kv, 'tree_file', 'tree.npy')
      call kv_add(kv, 'tree_columns', 'id start count child_a child_b round rg gamma_target gamma_used outcome attempts relax')
      call kv_add(kv, 'tree_notes', 'ids and start are 1-based; leaves have children 0, round 0, outcome -1; ' // &
                  'outcome 0 exact, 1 not exact (clamped/relaxed), 2 ballistic; ' // &
                  'monomers of node = pos[start-1 : start-1+count]; ' // &
                  'attempts: contact attempts used; relax: 0 = first Gamma, 1-7 = relaxed, 8 = ballistic')
    end if

    want_text = (trim(text_mode) == 'yes') .or. (trim(text_mode) == 'auto' .and. nact <= TEXT_AUTO_MAX)
    if (want_text) call kv_add(kv, 'coords_file', 'coords.txt')

    if (verbose) then
      call prog_on(.true.); call prog_stage('writing files')
    end if
    if (mkdir) then
      call make_dir(dir, ok)
      if (.not. ok) call fail('cannot create directory ' // trim(dir))
    end if
    call write_npy_real2(trim(dir) // '/pos.npy', pos, ok)
    if (.not. ok) call fail('cannot write pos.npy')
    call write_npy_real1(trim(dir) // '/rad.npy', rad, ok)
    if (.not. ok) call fail('cannot write rad.npy')
    if (ccares) then
      call write_npy_real2(trim(dir) // '/tree.npy', cr%tree, ok)
      if (.not. ok) call fail('cannot write tree.npy')
    end if
    if (want_text) then
      call write_coords_txt(trim(dir) // '/coords.txt', kv, pos, rad, ok)
      if (.not. ok) call fail('cannot write coords.txt')
    end if
    call write_kv(trim(dir) // '/run.txt', kv, ok)
    if (.not. ok) call fail('cannot write run.txt')

    if (verbose) then
      write(output_unit, '(a,a,a,i0,a,f6.3,a,f6.3,a,a)') 'DONE ', trim(method_used), ' N=', n, ' Df=', df, &
           ' kf=', kf, ' seed=', trim(i8str(sd))
    if (auto_pc) write(output_unit, '(a)') '  note: size ratio below 1e-4 or failing: particle-cluster used'
      write(output_unit, '(a,es12.5,a,f9.6,a,f8.5,a,f7.4)') '  Rg=', rg, '  N/(kf Rg^Df)=', &
           real(n, dp) / (kf * rg ** df), '  fitted Df=', dffit, '  exact=', exactfrac
      write(output_unit, '(a,f10.3,a,a)') '  time ', secs, ' s  -> ', trim(dir)
      if (pcres) then
        write(output_unit, '(a,i0,a,f6.3,a,f9.1,a,f9.1,a,f7.2)') '  index rebuilds ', g%nrebuild, &
             ', sampled steps ', real(g%nsampled, dp) / n, ', exact path: visited/step ', &
             real(g%nvisit, dp) / max(1_i8, g%nexactpath), ', candidates/step ', &
             real(g%ncandsum, dp) / max(1_i8, g%nexactpath), ', draws/sampled step ', &
             real(g%ndraws, dp) / max(1_i8, g%nsampled)
      else
        write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,i0)') '  subclusters ', cr%nsub, ' (ns=', cr%ns, '), merges ', &
             cr%nmerge, ', exact ', cr%nexactmerge, ', ballistic ', cr%nballistic
        if (ratio_sched .and. xused > 0) then
          write(output_unit, '(a,es9.3,a)') '  size ratio x = ', xused, ' (schedule; trials: ' // &
               trim(adjustl(trials)) // ')'
        else if (ratio_auto .and. xused > 0) then
          write(output_unit, '(a,f6.3,a)') '  size ratio x = ', xused, ' (largest with every merge exact; trials: ' // &
               trim(adjustl(trials)) // ')'
        else if (ratio > 0 .and. .not. (ratio_auto .or. ratio_sched)) then
          write(output_unit, '(a,f6.3)') '  size ratio x = ', ratio
        end if
      end if
    end if

    write(line, '(i12,es16.7,es16.7,f10.5,f10.4,f10.3)') sd, rg, real(n, dp) / (kf * rg ** df), dffit, exactfrac, secs
  end subroutine run_one

  ! The helpers below return fixed-length strings on purpose. For a call of a function
  ! with a deferred-length result (character(len=:), allocatable), gfortran keeps the
  ! returned length in a static variable of the caller: the threads of a --seeds batch
  ! share it, and run.txt got another thread's length (truncated or NUL-padded values).
  ! Left-justified decimal digits; callers trim.
  function i8str(v) result(s)
    integer(i8), intent(in) :: v
    character(len=24) :: s
    write(s, '(i0)') v
  end function i8str

  subroutine fail(msg)
    character(len=*), intent(in) :: msg
    write(error_unit, '(a)') 'fastfrac: ' // msg
    error stop 2
  end subroutine fail

  subroutine usage()
    write(output_unit, '(a)') 'fastfrac ' // FF_VERSION // ' - tunable fractal aggregates', &
      '', &
      'Usage: fastfrac [options]   (--key=value or --key value)', &
      '  --method=cca|pc      cca = cluster-cluster (default). Above Df 2.3 with the largest size ratio', &
      '                       that keeps the law exact (see --ratio); pc only if none works', &
      '                       pc = particle-cluster', &
      '  --jkr-d0=X           construct every contact at the JKR equilibrium overlap', &
      '                       instead of an exact point touch: d_eq = r_i + r_j - X (2 R)^(1/3),', &
      '                       R = r_i r_j/(r_i + r_j), with X the equilibrium overlap of an equal', &
      '                       unit-radius pair, 0 <= X <= 0.2 (default 0). The aggregate is then', &
      '                       force-free under a JKR contact law. X = (3/2)^(1/3) (pi gamma /', &
      '                       (E* a_u))^(2/3) ~ 1e-3 for 0.1 um silicates (viewer: calculator)', &
      '  --jkr-material=GAMMA:E:NU:AU  compute --jkr-d0 from material data and record it in run.txt:', &
      '                       surface energy GAMMA (erg/cm^2 = mJ/m^2), Young modulus E (GPa),', &
      '                       Poisson ratio NU, and the intended physical radius AU (um) of one', &
      '                       code unit (quartz: 25:54:0.17:AU; water ice: 37:7:0.25:AU)', &
      '  --force-cca          equal-size merges also above Df 2.3 (exact up to ~2.45 at moderate N; slower)', &
      '  --adaptive           cca, experimental: if a merge cannot meet the exact Gamma, merge the', &
      '                       pieces of the smaller cluster (its merge tree, down to monomers) instead', &
      '  --attempts=auto|K    cca contact attempts at the exact Gamma per merge (default auto:', &
      '                       max(5000, N_A + N_B, 20 min(N_A, N_B)))', &
      '  --ratio=X|schedule|auto  cca: size ratio N_B/N_A of every merge (0 < X <= 1). schedule (default', &
      '                       above Df 2.3): log10 x = -8 (Df - 2.3), the same for every N; auto:', &
      '                       largest X of 1, 0.5, ..., 0.001 with every merge exact (about two builds)', &
      '                       1 = balanced; small X = accretion of small clusters, for high Df)', &
      '  --pc-group=K         experimental: particle-cluster steps enforce the law after every K', &
      '  --pc-spread=S        monomers; the others scatter (squared distance x (1 +- S)), default 1, 0', &
      '  --sigma-g=S          polydisperse: log-normal radii, geometric std S (>= 1, default 1), geometric', &
      '                       mean 1, truncated at |ln a| <= 2 ln S. Tunable: k_f must lie in a workable', &
      '                       range (--kf-window prints it; --kf required outside the range where the', &
      '                       monodisperse default fits); masses ~ a^3', &
      '  --kf-window          print the workable k_f range for --df and --sigma-g, and stop', &
      '  --nbmin=M            polydisperse size ratio: smallest piece in monomers (default 64)', &
      '  --ns=auto|M          cca subcluster size (default auto: max(4, min(32, round(N^0.4))))', &
      '  --n=N                number of monomers (default 1000)', &
      '  --df=D               fractal dimension, 1...3 (default 1.8)', &
      '  --kf=auto|K          prefactor (default auto, function of Df)', &
      '  --seed=S             random seed, 0...4294967295 (default 1)', &
      '  --seeds=A:B          batch: one aggregate per seed A..B, built in parallel (one per', &
      '                       thread), written to DIR/seed_<seed>/, summary in DIR/batch.txt', &
      '  --out=DIR            run directory (default fastfrac_run)', &
      '  --text=auto|yes|no   write coords.txt (auto: N <= 100000)', &
      '  --raw                pc: keep the growth frame (default: centre of mass at origin)', &
      '  --quiet              no progress or summary on stdout', &
      '  --version, --help', &
      '', &
      'Threads: OMP_NUM_THREADS.'
  end subroutine usage

  ! The exact command that reproduces one run, for run.txt: the arguments as given,
  ! with the seed pinned to the one used and --out pinned to this run's directory,
  ! so a --seeds batch member's line recreates that member alone. (kv values hold
  ! 512 characters; a command that long is truncated. Fixed-length result: see i8str.)
  function repro_command(sd, dir) result(cmd)
    integer(i8), intent(in) :: sd
    character(len=*), intent(in) :: dir
    character(len=512) :: cmd
    character(len=:), allocatable :: c
    character(len=1024) :: arg, key
    integer :: i, na, eq
    logical :: novalue
    c = 'fastfrac'
    na = command_argument_count()
    i = 1
    do while (i <= na)
      call get_command_argument(i, arg)
      eq = index(arg, '=')
      if (eq > 0) then
        key = arg(3:eq - 1)
      else
        key = arg(3:)
      end if
      select case (trim(key))                 ! the same no-value list as parse_args
      case ('raw', 'quiet', 'force-cca', 'adaptive', 'help', 'version', 'kf-window')
        novalue = .true.
      case default
        novalue = .false.
      end select
      select case (trim(key))
      case ('seed', 'seeds', 'out')           ! replaced by the pinned values below
        if (eq == 0) i = i + 1                ! their value may be the next argument
      case default
        call add_token(c, trim(arg))
        if (eq == 0 .and. .not. novalue .and. i < na) then
          call get_command_argument(i + 1, arg)
          call add_token(c, trim(arg))
          i = i + 1
        end if
      end select
      i = i + 1
    end do
    call add_token(c, '--out=' // trim(dir))
    cmd = c // ' --seed=' // trim(i8str(sd))
  end function repro_command

  ! append a token to a command line, single-quoted for the shell when it contains a space
  subroutine add_token(c, s)
    character(len=:), allocatable, intent(inout) :: c
    character(len=*), intent(in) :: s
    if (index(s, ' ') > 0) then
      c = c // " '" // s // "'"
    else
      c = c // ' ' // s
    end if
  end subroutine add_token

  subroutine parse_args()
    integer :: i, na, eq, ios, c
    logical :: cycle_ok
    character(len=1024) :: arg, key, val
    logical :: takes_value
    na = command_argument_count()
    i = 1
    do while (i <= na)
      call get_command_argument(i, arg)
      if (arg(1:2) /= '--') call fail('unexpected argument: ' // trim(arg))
      eq = index(arg, '=')
      takes_value = .true.
      if (eq > 0) then
        key = arg(3:eq - 1); val = arg(eq + 1:)
      else
        key = arg(3:); val = ''
        select case (trim(key))
        case ('raw', 'quiet', 'force-cca', 'adaptive', 'help', 'version', 'kf-window')
          takes_value = .false.
        case default
          if (i == na) call fail('missing value for --' // trim(key))
          i = i + 1
          call get_command_argument(i, val)
        end select
      end if
      if (.not. takes_value .and. eq > 0) call fail('--' // trim(key) // ' takes no value')
      select case (trim(key))
      case ('method')
        method = val
      case ('attempts')
        if (trim(val) == 'auto') then
          attempts = 0
        else
          read(val, *, iostat=ios) attempts
          if (ios /= 0 .or. attempts < 1) call fail('bad --attempts: ' // trim(val))
        end if
      case ('ratio')
        ios = 0
        if (trim(val) == 'auto') then
          ratio_auto = .true.; ratio = 1.0_dp
          cycle_ok = .true.
        else if (trim(val) == 'schedule' .or. trim(val) == 'predict') then
          ratio_sched = .true.; ratio = 1.0_dp
          cycle_ok = .true.
        else
          cycle_ok = .false.
        end if
        if (.not. cycle_ok) read(val, *, iostat=ios) ratio
        if (ios /= 0 .or. .not. (ratio > 0.0_dp .and. ratio <= 1.0_dp)) call fail('bad --ratio (0 < x <= 1): ' // trim(val))
      case ('pc-group')
        read(val, *, iostat=ios) pc_default_group
        if (ios /= 0 .or. pc_default_group < 1) call fail('bad --pc-group (>= 1): ' // trim(val))
      case ('pc-spread')
        read(val, *, iostat=ios) pc_default_spread
        if (ios /= 0 .or. abs(pc_default_spread) > 1) call fail('bad --pc-spread (-1...1; < 0: inward only): ' // trim(val))
      case ('ns')
        if (trim(val) == 'auto') then
          ns = 0
        else
          read(val, *, iostat=ios) ns
          if (ios /= 0 .or. ns < 2) call fail('bad --ns (auto or >= 2): ' // trim(val))
        end if
      case ('n')
        read(val, *, iostat=ios) n
        if (ios /= 0) call fail('bad --n: ' // trim(val))
      case ('df')
        read(val, *, iostat=ios) df
        if (ios /= 0) call fail('bad --df: ' // trim(val))
      case ('jkr-d0')
        read(val, *, iostat=ios) jkr_d0
        if (ios /= 0 .or. jkr_d0 < 0.0_dp .or. jkr_d0 > 0.2_dp) &
          call fail('bad --jkr-d0 (0 <= d0 <= 0.2): ' // trim(val))
        jkr_d0_set = .true.
      case ('jkr-material')
        ! GAMMA:E:NU:AU (gamma erg/cm^2, E GPa, Poisson nu, unit radius a_u um):
        ! d0 is computed below and the material recorded in run.txt
        block
          character(len=1024) :: v4
          integer :: kq
          v4 = val
          do kq = 1, len_trim(v4)
            if (v4(kq:kq) == ':') v4(kq:kq) = ' '
          end do
          read(v4, *, iostat=ios) jkr_gamma, jkr_E, jkr_nu, jkr_au
        end block
        if (ios /= 0 .or. .not. (jkr_gamma > 0.0_dp .and. jkr_E > 0.0_dp .and. jkr_au > 0.0_dp) &
            .or. jkr_nu < 0.0_dp .or. jkr_nu >= 0.5_dp) &
          call fail('bad --jkr-material (GAMMA:E:NU:AU, gamma erg/cm^2 > 0, E GPa > 0, ' // &
                    '0 <= nu < 0.5, a_u um > 0): ' // trim(val))
        jkr_mat_set = .true.
      case ('nbmin')                            ! polydisperse size ratio: smallest piece (default 64)
        read(val, *, iostat=ios) ratio_nbmin_poly
        if (ios /= 0 .or. ratio_nbmin_poly < 1) call fail('bad --nbmin: ' // trim(val))
      case ('kf-window')
        kf_query = .true.
      case ('sigma-g', 'sigma_g')
        read(val, *, iostat=ios) sigma_g
        if (ios /= 0) call fail('bad --sigma-g: ' // trim(val))
      case ('kf')
        if (trim(val) == 'auto') then
          kf_is_auto = .true.
        else
          read(val, *, iostat=ios) kf
          if (ios /= 0) call fail('bad --kf: ' // trim(val))
          kf_is_auto = .false.
        end if
      case ('seed')
        read(val, *, iostat=ios) seed
        if (ios /= 0 .or. seed < 0 .or. seed > 4294967295_i8) call fail('bad --seed: ' // trim(val))
      case ('seeds')
        c = index(val, ':')
        if (c == 0) call fail('bad --seeds (A:B): ' // trim(val))
        read(val(1:c - 1), *, iostat=ios) seed
        if (ios == 0) read(val(c + 1:), *, iostat=ios) seed_hi
        if (ios /= 0 .or. seed < 0 .or. seed_hi < seed .or. seed_hi > 4294967295_i8) &
          call fail('bad --seeds (A:B): ' // trim(val))
      case ('out')
        outdir = val
      case ('text')
        text_mode = val
        if (all(trim(text_mode) /= [character(len=8) :: 'auto', 'yes', 'no'])) call fail('bad --text: ' // trim(val))
      case ('raw')
        raw = .true.
      case ('quiet')
        quiet = .true.
      case ('force-cca')
        force_cca = .true.
      case ('adaptive')
        adaptive = .true.
      case ('help')
        call usage(); stop
      case ('version')
        write(output_unit, '(a)') 'fastfrac ' // FF_VERSION // ' (build ' // FF_BUILD // ')'; stop
      case default
        call fail('unknown option --' // trim(key) // '  (see --help)')
      end select
      i = i + 1
    end do
  end subroutine parse_args

end program fastfrac
