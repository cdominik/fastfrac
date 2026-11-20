! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Exact projected area of a sphere aggregate, and the direction in which it is
! largest. Used by fastfrac-check (projections of very large runs). The area is
! computed analytically (union of disks by Green's theorem over the uncovered
! boundary arcs), so its only error is roundoff; all trigonometry uses fdlibm,
! so results are bit-identical across machines.
module ff_proj
  use ff_kinds, only: dp, PI
  use ff_fdlibm, only: fd_sin, fd_cos, fd_acos, fd_atan2, js_hypot3
  implicit none
  private
  public :: proj_area, area_maxdir, perp_basis, eig3_sym

contains

  ! Orthonormal basis perpendicular to u (same construction as ff_cca).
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

  ! Eigenvalues (ascending) and eigenvectors (rows of e) of a symmetric 3x3
  ! matrix given as [axx ayy azz axy axz ayz]. Cyclic Jacobi, fixed sweep
  ! order: deterministic across machines.
  subroutine eig3_sym(a6, w, e)
    real(dp), intent(in) :: a6(6)
    real(dp), intent(out) :: w(3), e(9)
    real(dp) :: a(3, 3), v(3, 3), app, aqq, apq, c, s, t, tau, akp, akq, tmp
    integer :: sweep, ip, iq, k, i, j
    a = reshape([a6(1), a6(4), a6(5), a6(4), a6(2), a6(6), a6(5), a6(6), a6(3)], [3, 3])
    v = 0.0_dp
    do k = 1, 3
      v(k, k) = 1.0_dp
    end do
    do sweep = 1, 50
      if (abs(a(1, 2)) + abs(a(1, 3)) + abs(a(2, 3)) == 0.0_dp) exit
      do ip = 1, 2
        do iq = ip + 1, 3
          apq = a(ip, iq)
          if (apq == 0.0_dp) cycle
          app = a(ip, ip); aqq = a(iq, iq)
          tau = (aqq - app) / (2.0_dp * apq)
          if (tau >= 0.0_dp) then
            t = 1.0_dp / (tau + sqrt(1.0_dp + tau * tau))
          else
            t = -1.0_dp / (-tau + sqrt(1.0_dp + tau * tau))
          end if
          c = 1.0_dp / sqrt(1.0_dp + t * t); s = t * c
          a(ip, ip) = app - t * apq
          a(iq, iq) = aqq + t * apq
          a(ip, iq) = 0.0_dp; a(iq, ip) = 0.0_dp
          do k = 1, 3
            if (k == ip .or. k == iq) cycle
            akp = a(k, ip); akq = a(k, iq)
            a(k, ip) = c * akp - s * akq; a(ip, k) = a(k, ip)
            a(k, iq) = s * akp + c * akq; a(iq, k) = a(k, iq)
          end do
          do k = 1, 3
            akp = v(k, ip); akq = v(k, iq)
            v(k, ip) = c * akp - s * akq
            v(k, iq) = s * akp + c * akq
          end do
        end do
      end do
    end do
    w = [a(1, 1), a(2, 2), a(3, 3)]
    do i = 1, 2                                  ! sort ascending (insertion)
      do j = i + 1, 3
        if (w(j) < w(i)) then
          tmp = w(i); w(i) = w(j); w(j) = tmp
          do k = 1, 3
            tmp = v(k, i); v(k, i) = v(k, j); v(k, j) = tmp
          end do
        end if
      end do
    end do
    ! deterministic signs: largest |component| positive; right-handed e3 = e1 x e2
    do j = 1, 2
      k = 1
      if (abs(v(2, j)) > abs(v(k, j))) k = 2
      if (abs(v(3, j)) > abs(v(k, j))) k = 3
      if (v(k, j) < 0.0_dp) v(:, j) = -v(:, j)
    end do
    e(1:3) = v(:, 1); e(4:6) = v(:, 2)
    e(7:9) = [v(2, 1) * v(3, 2) - v(3, 1) * v(2, 2), &
              v(3, 1) * v(1, 2) - v(1, 1) * v(3, 2), &
              v(1, 1) * v(2, 2) - v(2, 1) * v(1, 2)]
  end subroutine eig3_sym

  ! Exact projected area of n spheres (radii rad) seen along nhat: the area of
  ! the union of the monomer disks in the projection plane, by Green's theorem
  ! over each disk's boundary arcs not covered by neighbouring disks. No
  ! sampling and no grid resolution: the only error is roundoff. A 2-D grid
  ! (cell = the largest overlap distance 2 a_max) finds the neighbours. uneq:
  ! radii differ - the general half-width (law of cosines) applies, a disk
  ! whose boundary lies inside a neighbour is dropped, and a neighbour inside
  ! the disk covers nothing; identical coincident disks keep the lowest index.
  function proj_area(n, pos, rad, uneq, nhat) result(area)
    integer, intent(in) :: n
    real(dp), intent(in) :: pos(3, n), rad(n)
    logical, intent(in) :: uneq
    real(dp), intent(in) :: nhat(3)
    real(dp) :: area
    real(dp) :: e1(3), e2(3), umin, vmin, du, dv, d2, d, th, al, a, b, ce, fac, ct
    real(dp), allocatable :: uw(:), vw(:), ivs(:), ive(:)
    integer, allocatable :: head(:), nxt(:)
    integer :: i, j, k, m, ncx, ncy, cx, cy, gx, gy
    logical :: dead
    call perp_basis(nhat, e1, e2)
    allocate(uw(n), vw(n), nxt(n), ivs(2 * n + 2), ive(2 * n + 2))
    fac = 0.5_dp                                  ! 1 / cell; cell = 2 a_max
    if (uneq) fac = 0.5_dp / maxval(rad(1:n))
    umin = 0.0_dp; vmin = 0.0_dp
    do i = 1, n
      uw(i) = e1(1) * pos(1, i) + e1(2) * pos(2, i) + e1(3) * pos(3, i)
      vw(i) = e2(1) * pos(1, i) + e2(2) * pos(2, i) + e2(3) * pos(3, i)
      if (i == 1) then
        umin = uw(1); vmin = vw(1)
      else
        umin = min(umin, uw(i)); vmin = min(vmin, vw(i))
      end if
    end do
    ncx = 1; ncy = 1
    do i = 1, n
      ncx = max(ncx, int((uw(i) - umin) * fac) + 1)
      ncy = max(ncy, int((vw(i) - vmin) * fac) + 1)
    end do
    allocate(head(ncx * ncy))
    head = 0
    do i = 1, n
      cx = min(ncx - 1, int((uw(i) - umin) * fac))
      cy = min(ncy - 1, int((vw(i) - vmin) * fac))
      j = 1 + cx + ncx * cy
      nxt(i) = head(j); head(j) = i
    end do
    area = 0.0_dp
    do i = 1, n
      cx = min(ncx - 1, int((uw(i) - umin) * fac))
      cy = min(ncy - 1, int((vw(i) - vmin) * fac))
      m = 0
      dead = .false.
      do gy = max(0, cy - 1), min(ncy - 1, cy + 1)
        do gx = max(0, cx - 1), min(ncx - 1, cx + 1)
          j = head(1 + gx + ncx * gy)
          do while (j /= 0)
            if (j /= i) then
              du = uw(j) - uw(i); dv = vw(j) - vw(i)
              d2 = du * du + dv * dv
              ct = rad(i) + rad(j)
              if (d2 < ct * ct) then
                d = sqrt(d2)
                if (uneq) then
                  if (d <= 0.0_dp .and. rad(j) == rad(i)) then
                    if (j < i) dead = .true.      ! identical disks: keep the lowest index
                  else if (d <= rad(j) - rad(i)) then
                    dead = .true.                 ! i's boundary entirely inside j
                  else if (d <= rad(i) - rad(j)) then
                    continue                      ! j entirely inside i: covers nothing
                  else
                    ! the arc of circle i inside disk j: half-width from the
                    ! law of cosines, about the direction of j, split at +-pi
                    th = fd_atan2(dv, du)
                    al = fd_acos(max(-1.0_dp, min(1.0_dp, &
                         (d2 + rad(i) * rad(i) - rad(j) * rad(j)) / (2.0_dp * d * rad(i)))))
                    a = th - al; b = th + al
                    if (a < -PI) then
                      m = m + 1; ivs(m) = a + 2.0_dp * PI; ive(m) = PI
                      m = m + 1; ivs(m) = -PI; ive(m) = b
                    else if (b > PI) then
                      m = m + 1; ivs(m) = a; ive(m) = PI
                      m = m + 1; ivs(m) = -PI; ive(m) = b - 2.0_dp * PI
                    else
                      m = m + 1; ivs(m) = a; ive(m) = b
                    end if
                  end if
                else if (d <= 0.0_dp) then
                  if (j < i) dead = .true.
                else
                  ! equal unit disks: the arc of disk i inside disk j has
                  ! half-width acos(d/2) about the direction of j
                  th = fd_atan2(dv, du)
                  al = fd_acos(0.5_dp * d)
                  a = th - al; b = th + al
                  if (a < -PI) then
                    m = m + 1; ivs(m) = a + 2.0_dp * PI; ive(m) = PI
                    m = m + 1; ivs(m) = -PI; ive(m) = b
                  else if (b > PI) then
                    m = m + 1; ivs(m) = a; ive(m) = PI
                    m = m + 1; ivs(m) = -PI; ive(m) = b - 2.0_dp * PI
                  else
                    m = m + 1; ivs(m) = a; ive(m) = b
                  end if
                end if
              end if
            end if
            j = nxt(j)
          end do
        end do
      end do
      if (dead) cycle
      if (m == 0) then
        area = area + PI * rad(i) * rad(i)        ! free disk: centre terms cancel
        cycle
      end if
      do k = 2, m                                 ! insertion sort by arc start
        a = ivs(k); b = ive(k)
        j = k - 1
        do while (j >= 1)
          if (ivs(j) <= a) exit
          ivs(j + 1) = ivs(j); ive(j + 1) = ive(j)
          j = j - 1
        end do
        ivs(j + 1) = a; ive(j + 1) = b
      end do
      ce = ive(1)                                 ! sweep: gaps between covered arcs
      do k = 2, m
        if (ivs(k) > ce) then
          call arc_add(area, rad(i), uw(i), vw(i), ce, ivs(k))
          ce = ive(k)
        else
          ce = max(ce, ive(k))
        end if
      end do
      if (ivs(1) + 2.0_dp * PI > ce) call arc_add(area, rad(i), uw(i), vw(i), ce, ivs(1) + 2.0_dp * PI)
    end do
  end function proj_area

  ! Green's theorem contribution of the circle arc [a, b] (radius r) of the
  ! disk at (cx, cy): A = 1/2 integral (x dy - y dx) = 1/2 [r^2 (b - a)
  ! + r cx (sin b - sin a) - r cy (cos b - cos a)]. b <= a + 2 pi <= 3 pi
  ! stays in fd_sin/fd_cos range.
  subroutine arc_add(area, r, cx, cy, a, b)
    real(dp), intent(inout) :: area
    real(dp), intent(in) :: r, cx, cy, a, b
    area = area + 0.5_dp * (r * r * (b - a) + r * cx * (fd_sin(b) - fd_sin(a)) &
                            - r * cy * (fd_cos(b) - fd_cos(a)))
  end subroutine arc_add

  ! Direction of maximal exact projected area: a deterministic Fibonacci
  ! hemisphere scan (the area is even in nhat), seeded with the largest-inertia
  ! axis of the n monomers (masses rad^3) - so the chosen direction never
  ! presents less area than the largest-inertia axis - then a shrinking
  ! tangent-step pattern search. No RNG. aseed is the area along the inertia
  ! seed (abest >= aseed). uneq: the radii differ.
  subroutine area_maxdir(n, pos, rad, uneq, best, abest, aseed)
    integer, intent(in) :: n
    real(dp), intent(in) :: pos(3, n), rad(n)
    logical, intent(in) :: uneq
    real(dp), intent(out) :: best(3), abest, aseed
    integer, parameter :: MDIR = 128
    real(dp), parameter :: GOLD = 0.61803398874989484820_dp
    real(dp) :: ei(9), wi(3), com(3), mxx, myy, mzz, mxy, mxz, myz, q(3)
    real(dp) :: d(3), t1(3), t2(3), tdir(3), cand(3)
    real(dp) :: abest_l, a, h, z, s, ph, ch, sh, mw, msum
    integer :: i, k, j
    logical :: moved
    com = 0.0_dp; msum = 0.0_dp
    do i = 1, n
      mw = rad(i) * rad(i) * rad(i)               ! mass (equal sizes: exactly 1)
      com = com + mw * pos(:, i)
      msum = msum + mw
    end do
    com = com / msum
    mxx = 0.0_dp; myy = 0.0_dp; mzz = 0.0_dp; mxy = 0.0_dp; mxz = 0.0_dp; myz = 0.0_dp
    do i = 1, n
      mw = rad(i) * rad(i) * rad(i)
      q = pos(:, i) - com
      mxx = mxx + mw * q(1) * q(1); myy = myy + mw * q(2) * q(2); mzz = mzz + mw * q(3) * q(3)
      mxy = mxy + mw * q(1) * q(2); mxz = mxz + mw * q(1) * q(3); myz = myz + mw * q(2) * q(3)
    end do
    call eig3_sym([myy + mzz, mxx + mzz, mxx + myy, -mxy, -mxz, -myz], wi, ei)
    best = ei(7:9)
    aseed = proj_area(n, pos, rad, uneq, best)
    abest_l = aseed
    do k = 1, MDIR
      z = (real(k, dp) - 0.5_dp) / real(MDIR, dp)
      s = sqrt(1.0_dp - z * z)
      ph = 2.0_dp * PI * mod(real(k, dp) * GOLD, 1.0_dp)
      d = [s * fd_cos(ph), s * fd_sin(ph), z]
      a = proj_area(n, pos, rad, uneq, d)
      if (a > abest_l) then
        abest_l = a; best = d
      end if
    end do
    h = 0.4_dp
    do while (h > 1.0e-3_dp)
      call perp_basis(best, t1, t2)
      ch = fd_cos(h); sh = fd_sin(h)
      moved = .false.
      do j = 1, 4
        select case (j)
        case (1); tdir = t1
        case (2); tdir = -t1
        case (3); tdir = t2
        case default; tdir = -t2
        end select
        cand = ch * best + sh * tdir              ! unit by construction
        a = proj_area(n, pos, rad, uneq, cand)
        if (a > abest_l) then
          abest_l = a; best = cand
          moved = .true.
          exit
        end if
      end do
      if (.not. moved) h = 0.5_dp * h
    end do
    abest = abest_l
  end subroutine area_maxdir

end module ff_proj
