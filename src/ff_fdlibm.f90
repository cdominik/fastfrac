! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Port of fdlibm sin, cos, pow and acos as used by V8 (src/base/ieee754.cc, from
! FreeBSD msun / Sun fdlibm; original notice below). With these instead of the
! system libm, results are identical on every machine (the system libm of macOS
! and Linux differ in the last bit), so aggregates are bit-identical across platforms.
!
! Arguments of sin/cos beyond 2^19*pi/2 (never used by the builder) fall back
! to the compiler's intrinsic instead of porting __kernel_rem_pio2.
!
! ====================================================
! Copyright (C) 1993-2004 by Sun Microsystems, Inc. All rights reserved.
!
! Permission to use, copy, modify, and distribute this
! software is freely granted, provided that this notice
! is preserved.
! ====================================================
module ff_fdlibm
  use ff_kinds, only: dp, i8, i4
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf, ieee_quiet_nan
  implicit none
  private
  public :: fd_sin, fd_cos, fd_pow, fd_acos, fd_log, fd_atan2, js_hypot3

  integer(i8), parameter :: M32 = 4294967295_i8

contains

  ! ---------- word access (high word signed, low word unsigned in int64) ----------
  pure integer(i8) function bits(x)
    real(dp), intent(in) :: x
    bits = transfer(x, 0_i8)
  end function bits

  pure integer(i8) function wrap32(v)       ! low 32 bits as a signed 32-bit value
    integer(i8), intent(in) :: v
    wrap32 = iand(v, M32)
    if (wrap32 >= 2147483648_i8) wrap32 = wrap32 - 4294967296_i8
  end function wrap32

  pure integer(i8) function hiw(x)
    real(dp), intent(in) :: x
    hiw = wrap32(shiftr(bits(x), 32))
  end function hiw

  pure integer(i8) function low(x)
    real(dp), intent(in) :: x
    low = iand(bits(x), M32)
  end function low

  pure real(dp) function from_words(h, l)
    integer(i8), intent(in) :: h, l
    from_words = transfer(ior(shiftl(iand(h, M32), 32), iand(l, M32)), 1.0_dp)
  end function from_words

  pure real(dp) function set_low0(x)        ! SET_LOW_WORD(x, 0)
    real(dp), intent(in) :: x
    set_low0 = from_words(hiw(x), 0_i8)
  end function set_low0

  ! ---------- kernels ----------
  pure real(dp) function kernel_cos(x, y)
    real(dp), intent(in) :: x, y
    real(dp), parameter :: one = 1.0_dp, &
      C1 = 4.16666666666666019037e-02_dp, C2 = -1.38888888888741095749e-03_dp, &
      C3 = 2.48015872894767294178e-05_dp, C4 = -2.75573143513906633035e-07_dp, &
      C5 = 2.08757232129817482790e-09_dp, C6 = -1.13596475577881948265e-11_dp
    real(dp) :: a, iz, z, r, qx
    integer(i8) :: ix
    ix = iand(hiw(x), 2147483647_i8)
    if (ix < int(z'3E400000', i8)) then
      if (int(x) == 0) then
        kernel_cos = one; return
      end if
    end if
    z = x * x
    r = z * (C1 + z * (C2 + z * (C3 + z * (C4 + z * (C5 + z * C6)))))
    if (ix < int(z'3FD33333', i8)) then
      kernel_cos = one - (0.5_dp * z - (z * r - x * y))
    else
      if (ix > int(z'3FE90000', i8)) then
        qx = 0.28125_dp
      else
        qx = from_words(ix - int(z'00200000', i8), 0_i8)
      end if
      iz = 0.5_dp * z - qx
      a = one - qx
      kernel_cos = a - (iz - (z * r - x * y))
    end if
  end function kernel_cos

  pure real(dp) function kernel_sin(x, y, iy)
    real(dp), intent(in) :: x, y
    integer, intent(in) :: iy
    real(dp), parameter :: half = 0.5_dp, &
      S1 = -1.66666666666666324348e-01_dp, S2 = 8.33333333332248946124e-03_dp, &
      S3 = -1.98412698298579493134e-04_dp, S4 = 2.75573137070700676789e-06_dp, &
      S5 = -2.50507602534068634195e-08_dp, S6 = 1.58969099521155010221e-10_dp
    real(dp) :: z, r, v
    integer(i8) :: ix
    ix = iand(hiw(x), 2147483647_i8)
    if (ix < int(z'3E400000', i8)) then
      if (int(x) == 0) then
        kernel_sin = x; return
      end if
    end if
    z = x * x
    v = z * x
    r = S2 + z * (S3 + z * (S4 + z * (S5 + z * S6)))
    if (iy == 0) then
      kernel_sin = x + v * (S1 + z * r)
    else
      kernel_sin = x - ((z * (half * y - v * r) - y) - v * S1)
    end if
  end function kernel_sin

  ! Remainder of x mod pi/2 in y(1)+y(2); returns n. ok = .false. for |x| > 2^19*pi/2.
  pure subroutine rem_pio2(x, y, n, ok)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: y(2)
    integer, intent(out) :: n
    logical, intent(out) :: ok
    logical :: quick
    integer(i8), parameter :: npio2_hw(32) = [ &
      int(z'3FF921FB', i8), int(z'400921FB', i8), int(z'4012D97C', i8), int(z'401921FB', i8), &
      int(z'401F6A7A', i8), int(z'4022D97C', i8), int(z'4025FDBB', i8), int(z'402921FB', i8), &
      int(z'402C463A', i8), int(z'402F6A7A', i8), int(z'4031475C', i8), int(z'4032D97C', i8), &
      int(z'40346B9C', i8), int(z'4035FDBB', i8), int(z'40378FDB', i8), int(z'403921FB', i8), &
      int(z'403AB41B', i8), int(z'403C463A', i8), int(z'403DD85A', i8), int(z'403F6A7A', i8), &
      int(z'40407E4C', i8), int(z'4041475C', i8), int(z'4042106C', i8), int(z'4042D97C', i8), &
      int(z'4043A28C', i8), int(z'40446B9C', i8), int(z'404534AC', i8), int(z'4045FDBB', i8), &
      int(z'4046C6CB', i8), int(z'40478FDB', i8), int(z'404858EB', i8), int(z'404921FB', i8)]
    real(dp), parameter :: half = 0.5_dp, &
      invpio2 = 6.36619772367581382433e-01_dp, &
      pio2_1 = 1.57079632673412561417e+00_dp, pio2_1t = 6.07710050650619224932e-11_dp, &
      pio2_2 = 6.07710050630396597660e-11_dp, pio2_2t = 2.02226624879595063154e-21_dp, &
      pio2_3 = 2.02226624871116645580e-21_dp, pio2_3t = 8.47842766036889956997e-32_dp
    real(dp) :: z, w, t, r, fn
    integer(i8) :: hx, ix, j, i, high
    ok = .true.
    hx = hiw(x)
    ix = iand(hx, 2147483647_i8)
    if (ix <= int(z'3FE921FB', i8)) then
      y(1) = x; y(2) = 0.0_dp; n = 0; return
    end if
    if (ix < int(z'4002D97C', i8)) then
      if (hx > 0) then
        z = x - pio2_1
        if (ix /= int(z'3FF921FB', i8)) then
          y(1) = z - pio2_1t
          y(2) = (z - y(1)) - pio2_1t
        else
          z = z - pio2_2
          y(1) = z - pio2_2t
          y(2) = (z - y(1)) - pio2_2t
        end if
        n = 1
      else
        z = x + pio2_1
        if (ix /= int(z'3FF921FB', i8)) then
          y(1) = z + pio2_1t
          y(2) = (z - y(1)) + pio2_1t
        else
          z = z + pio2_2
          y(1) = z + pio2_2t
          y(2) = (z - y(1)) + pio2_2t
        end if
        n = -1
      end if
      return
    end if
    if (ix <= int(z'413921FB', i8)) then
      t = abs(x)
      n = int(t * invpio2 + half)
      fn = real(n, dp)
      r = t - fn * pio2_1
      w = fn * pio2_1t
      ! C: n < 32 && ix != npio2_hw[n-1]. Fortran's .and. does not short-circuit, so the table must
      ! only be read for n < 32 (otherwise an out-of-bounds read; the result was unaffected).
      quick = .false.
      if (n < 32) quick = ix /= npio2_hw(max(n, 1))
      if (quick) then
        y(1) = r - w
      else
        j = shiftr(ix, 20)
        y(1) = r - w
        high = iand(shiftr(bits(y(1)), 32), M32)
        i = j - iand(shiftr(high, 20), int(z'7FF', i8))
        if (i > 16) then
          t = r
          w = fn * pio2_2
          r = t - w
          w = fn * pio2_2t - ((t - r) - w)
          y(1) = r - w
          high = iand(shiftr(bits(y(1)), 32), M32)
          i = j - iand(shiftr(high, 20), int(z'7FF', i8))
          if (i > 49) then
            t = r
            w = fn * pio2_3
            r = t - w
            w = fn * pio2_3t - ((t - r) - w)
            y(1) = r - w
          end if
        end if
      end if
      y(2) = (r - y(1)) - w
      if (hx < 0) then
        y = -y; n = -n
      end if
      return
    end if
    y = 0.0_dp; n = 0; ok = .false.
  end subroutine rem_pio2

  ! ---------- public ----------
  real(dp) function fd_cos(x)
    real(dp), intent(in) :: x
    real(dp) :: y(2)
    integer(i8) :: ix
    integer :: n
    logical :: ok
    ix = iand(hiw(x), 2147483647_i8)
    if (ix <= int(z'3FE921FB', i8)) then
      fd_cos = kernel_cos(x, 0.0_dp)
    else if (ix >= int(z'7FF00000', i8)) then
      fd_cos = x - x
    else
      call rem_pio2(x, y, n, ok)
      if (.not. ok) then
        fd_cos = cos(x); return
      end if
      select case (iand(n, 3))
      case (0); fd_cos = kernel_cos(y(1), y(2))
      case (1); fd_cos = -kernel_sin(y(1), y(2), 1)
      case (2); fd_cos = -kernel_cos(y(1), y(2))
      case default; fd_cos = kernel_sin(y(1), y(2), 1)
      end select
    end if
  end function fd_cos

  real(dp) function fd_sin(x)
    real(dp), intent(in) :: x
    real(dp) :: y(2)
    integer(i8) :: ix
    integer :: n
    logical :: ok
    ix = iand(hiw(x), 2147483647_i8)
    if (ix <= int(z'3FE921FB', i8)) then
      fd_sin = kernel_sin(x, 0.0_dp, 0)
    else if (ix >= int(z'7FF00000', i8)) then
      fd_sin = x - x
    else
      call rem_pio2(x, y, n, ok)
      if (.not. ok) then
        fd_sin = sin(x); return
      end if
      select case (iand(n, 3))
      case (0); fd_sin = kernel_sin(y(1), y(2), 1)
      case (1); fd_sin = kernel_cos(y(1), y(2))
      case (2); fd_sin = -kernel_sin(y(1), y(2), 1)
      case default; fd_sin = -kernel_cos(y(1), y(2))
      end select
    end if
  end function fd_sin

  real(dp) function fd_pow(x, y) result(res)
    real(dp), intent(in) :: x, y
    real(dp), parameter :: bp(0:1) = [1.0_dp, 1.5_dp], &
      dp_h(0:1) = [0.0_dp, 5.84962487220764160156e-01_dp], &
      dp_l(0:1) = [0.0_dp, 1.35003920212974897128e-08_dp], &
      zero = 0.0_dp, one = 1.0_dp, two = 2.0_dp, two53 = 9007199254740992.0_dp, &
      L1 = 5.99999999999994648725e-01_dp, L2 = 4.28571428578550184252e-01_dp, &
      L3 = 3.33333329818377432918e-01_dp, L4 = 2.72728123808534006489e-01_dp, &
      L5 = 2.30660745775561754067e-01_dp, L6 = 2.06975017800338417784e-01_dp, &
      P1 = 1.66666666666666019037e-01_dp, P2 = -2.77777777770155933842e-03_dp, &
      P3 = 6.61375632143793436117e-05_dp, P4 = -1.65339022054652515390e-06_dp, &
      P5 = 4.13813679705723846039e-08_dp, &
      lg2 = 6.93147180559945286227e-01_dp, lg2_h = 6.93147182464599609375e-01_dp, &
      lg2_l = -1.90465429995776804525e-09_dp, ovt = 8.0085662595372944372e-17_dp, &
      cp = 9.61796693925975554329e-01_dp, cp_h = 9.61796700954437255859e-01_dp, &
      cp_l = -7.02846165095275826516e-09_dp, ivln2 = 1.44269504088896338700e+00_dp, &
      ivln2_h = 1.44269502162933349609e+00_dp, ivln2_l = 1.92596299112661746887e-08_dp
    real(dp) :: z, ax, z_h, z_l, p_h, p_l, y1, t1, t2, r, s, t, u, v, w
    real(dp) :: ss, s2, s_h, s_l, t_h, t_l, inf
    integer(i8) :: i, j, k, yisint, n, hx, hy, ix, iy, lx, ly, jlow

    inf = ieee_value(1.0_dp, ieee_positive_inf)
    hx = hiw(x); lx = low(x); hy = hiw(y); ly = low(y)
    ix = iand(hx, 2147483647_i8); iy = iand(hy, 2147483647_i8)

    if (ior(iy, ly) == 0) then
      res = one; return
    end if
    if (ix > int(z'7ff00000', i8) .or. (ix == int(z'7ff00000', i8) .and. lx /= 0) .or. &
        iy > int(z'7ff00000', i8) .or. (iy == int(z'7ff00000', i8) .and. ly /= 0)) then
      res = x + y; return
    end if

    yisint = 0
    if (hx < 0) then
      if (iy >= int(z'43400000', i8)) then
        yisint = 2
      else if (iy >= int(z'3ff00000', i8)) then
        k = shiftr(iy, 20) - int(z'3ff', i8)
        if (k > 20) then
          j = shiftr(ly, int(52 - k))
          if (iand(shiftl(j, int(52 - k)), M32) == ly) yisint = 2 - iand(j, 1_i8)
        else if (ly == 0) then
          j = shiftr(iy, int(20 - k))
          if (shiftl(j, int(20 - k)) == iy) yisint = 2 - iand(j, 1_i8)
        end if
      end if
    end if

    if (ly == 0) then
      if (iy == int(z'7ff00000', i8)) then
        if (ior(ix - int(z'3ff00000', i8), lx) == 0) then
          res = y - y
        else if (ix >= int(z'3ff00000', i8)) then
          res = merge(y, zero, hy >= 0)
        else
          res = merge(-y, zero, hy < 0)
        end if
        return
      end if
      if (iy == int(z'3ff00000', i8)) then
        if (hy < 0) then
          res = one / x
        else
          res = x
        end if
        return
      end if
      if (hy == int(z'40000000', i8)) then
        res = x * x; return
      end if
      if (hy == int(z'3fe00000', i8)) then
        if (hx >= 0) then
          res = sqrt(x); return
        end if
      end if
    end if

    ax = abs(x)
    if (lx == 0) then
      if (ix == int(z'7ff00000', i8) .or. ix == 0 .or. ix == int(z'3ff00000', i8)) then
        z = ax
        if (hy < 0) z = one / z
        if (hx < 0) then
          if (ior(ix - int(z'3ff00000', i8), yisint) == 0) then
            z = ieee_value(1.0_dp, ieee_quiet_nan)
          else if (yisint == 1) then
            z = -z
          end if
        end if
        res = z; return
      end if
    end if

    n = shifta(hx, 31) + 1
    if (ior(n, yisint) == 0) then
      res = ieee_value(1.0_dp, ieee_quiet_nan); return
    end if

    s = one
    if (ior(n, yisint - 1) == 0) s = -one

    if (iy > int(z'41e00000', i8)) then
      if (iy > int(z'43f00000', i8)) then
        if (ix <= int(z'3fefffff', i8)) then
          res = merge(inf, zero, hy < 0); return
        end if
        if (ix >= int(z'3ff00000', i8)) then
          res = merge(inf, zero, hy > 0); return
        end if
      end if
      if (ix < int(z'3fefffff', i8)) then
        res = merge(s * inf, s * zero, hy < 0); return
      end if
      if (ix > int(z'3ff00000', i8)) then
        res = merge(s * inf, s * zero, hy > 0); return
      end if
      t = ax - one
      w = (t * t) * (0.5_dp - t * (0.3333333333333333333333_dp - t * 0.25_dp))
      u = ivln2_h * t
      v = t * ivln2_l - w * ivln2
      t1 = set_low0(u + v)
      t2 = v - (t1 - u)
    else
      n = 0
      if (ix < int(z'00100000', i8)) then
        ax = ax * two53
        n = n - 53
        ix = hiw(ax)
      end if
      n = n + shifta(ix, 20) - int(z'3ff', i8)
      j = iand(ix, int(z'000fffff', i8))
      ix = ior(j, int(z'3ff00000', i8))
      if (j <= int(z'3988E', i8)) then
        k = 0
      else if (j < int(z'BB67A', i8)) then
        k = 1
      else
        k = 0
        n = n + 1
        ix = ix - int(z'00100000', i8)
      end if
      ax = from_words(ix, low(ax))

      u = ax - bp(k)
      v = one / (ax + bp(k))
      ss = u * v
      s_h = set_low0(ss)
      t_h = from_words(ior(shiftr(ix, 1), int(z'20000000', i8)) + int(z'00080000', i8) + shiftl(k, 18), 0_i8)
      t_l = ax - (t_h - bp(k))
      s_l = v * ((u - s_h * t_h) - s_h * t_l)
      s2 = ss * ss
      r = s2 * s2 * (L1 + s2 * (L2 + s2 * (L3 + s2 * (L4 + s2 * (L5 + s2 * L6)))))
      r = r + s_l * (s_h + ss)
      s2 = s_h * s_h
      t_h = set_low0(3.0_dp + s2 + r)
      t_l = r - ((t_h - 3.0_dp) - s2)
      u = s_h * t_h
      v = s_l * t_h + t_l * ss
      p_h = set_low0(u + v)
      p_l = v - (p_h - u)
      z_h = cp_h * p_h
      z_l = cp_l * p_h + p_l * cp + dp_l(k)
      t = real(n, dp)
      t1 = set_low0(((z_h + z_l) + dp_h(k)) + t)
      t2 = z_l - (((t1 - t) - dp_h(k)) - z_h)
    end if

    y1 = set_low0(y)
    p_l = (y - y1) * t1 + y * t2
    p_h = y1 * t1
    z = p_l + p_h
    j = hiw(z); jlow = low(z)
    if (j >= int(z'40900000', i8)) then
      if (ior(j - int(z'40900000', i8), jlow) /= 0) then
        res = s * inf; return
      else
        if (p_l + ovt > z - p_h) then
          res = s * inf; return
        end if
      end if
    else if (iand(j, 2147483647_i8) >= int(z'4090cc00', i8)) then
      if (ior(j - wrap32(int(z'c090cc00', i8)), jlow) /= 0) then
        res = s * zero; return
      else
        if (p_l <= z - p_h) then
          res = s * zero; return
        end if
      end if
    end if

    i = iand(j, 2147483647_i8)
    k = shiftr(i, 20) - int(z'3ff', i8)
    n = 0
    if (i > int(z'3fe00000', i8)) then
      n = wrap32(j + shiftr(int(z'00100000', i8), int(k + 1)))
      k = shiftr(iand(n, 2147483647_i8), 20) - int(z'3ff', i8)
      t = from_words(iand(n, not(shiftr(int(z'000fffff', i8), int(k)))), 0_i8)
      n = shiftr(ior(iand(n, int(z'000fffff', i8)), int(z'00100000', i8)), int(20 - k))
      if (j < 0) n = -n
      p_h = p_h - t
    end if
    t = set_low0(p_l + p_h)
    u = t * lg2_h
    v = (p_l - (t - p_h)) * lg2 + t * lg2_l
    z = u + v
    w = v - (z - u)
    t = z * z
    t1 = z - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))))
    r = (z * t1) / ((t1 - two) - (w + z * w))
    z = one - (r - z)
    j = wrap32(hiw(z) + shiftl(n, 20))
    if (shifta(j, 20) <= 0) then
      z = scale(z, int(n))
    else
      z = from_words(j, low(z))
    end if
    res = s * z
  end function fd_pow

  ! fdlibm e_log.c (__ieee754_log), for reproducible log-normal radii on every platform.
  real(dp) function fd_log(x_in) result(res)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_negative_inf, ieee_quiet_nan
    real(dp), intent(in) :: x_in
    real(dp), parameter :: ln2_hi = 6.93147180369123816490e-01_dp, ln2_lo = 1.90821492927058770002e-10_dp, &
         two54 = 1.80143985094819840000e+16_dp, &
         Lg1 = 6.666666666666735130e-01_dp, Lg2 = 3.999999999940941908e-01_dp, &
         Lg3 = 2.857142874366239149e-01_dp, Lg4 = 2.222219843214978396e-01_dp, &
         Lg5 = 1.818357216161805012e-01_dp, Lg6 = 1.531383769920937332e-01_dp, &
         Lg7 = 1.479819860511658591e-01_dp
    real(dp) :: x, hfsq, f, s, z, R, w, t1, t2, dk
    integer(i8) :: hx, lx, i, j, k
    x = x_in
    hx = hiw(x); lx = low(x)
    k = 0
    if (hx < 1048576_i8) then                         ! x < 2**-1022
      if (ior(iand(hx, 2147483647_i8), iand(lx, M32)) == 0) then
        res = ieee_value(res, ieee_negative_inf); return   ! log(+-0) = -inf
      end if
      if (hx < 0) then
        res = ieee_value(res, ieee_quiet_nan); return      ! log(-#) = NaN
      end if
      k = k - 54; x = x * two54                       ! subnormal: scale up
      hx = hiw(x)
    end if
    if (hx >= 2146435072_i8) then
      res = x + x; return
    end if
    k = k + (shiftr(hx, 20) - 1023)
    hx = iand(hx, 1048575_i8)
    i = iand(hx + 614244_i8, 1048576_i8)
    x = from_words(ior(hx, ieor(i, 1072693248_i8)), low(x))   ! normalise x or x/2
    k = k + shiftr(i, 20)
    f = x - 1.0_dp
    if (iand(1048575_i8, 2_i8 + hx) < 3) then         ! |f| < 2**-20
      if (f == 0.0_dp) then
        if (k == 0) then
          res = 0.0_dp
        else
          dk = real(k, dp); res = dk * ln2_hi + dk * ln2_lo
        end if
        return
      end if
      R = f * f * (0.5_dp - 0.33333333333333333_dp * f)
      if (k == 0) then
        res = f - R
      else
        dk = real(k, dp); res = dk * ln2_hi - ((R - dk * ln2_lo) - f)
      end if
      return
    end if
    s = f / (2.0_dp + f)
    dk = real(k, dp)
    z = s * s
    i = hx - 398458_i8
    w = z * z
    j = 440401_i8 - hx
    t1 = w * (Lg2 + w * (Lg4 + w * Lg6))
    t2 = z * (Lg1 + w * (Lg3 + w * (Lg5 + w * Lg7)))
    i = ior(i, j)
    R = t2 + t1
    if (i > 0) then
      hfsq = 0.5_dp * f * f
      if (k == 0) then
        res = f - (hfsq - s * (hfsq + R))
      else
        res = dk * ln2_hi - ((hfsq - (s * (hfsq + R) + dk * ln2_lo)) - f)
      end if
    else
      if (k == 0) then
        res = f - s * (f - R)
      else
        res = dk * ln2_hi - ((s * (f - R) - dk * ln2_lo) - f)
      end if
    end if
  end function fd_log

  real(dp) function fd_acos(x) result(res)
    real(dp), intent(in) :: x
    real(dp), parameter :: one = 1.0_dp, pi = 3.14159265358979311600e+00_dp, &
      pio2_hi = 1.57079632679489655800e+00_dp, pio2_lo = 6.12323399573676603587e-17_dp, &
      pS0 = 1.66666666666666657415e-01_dp, pS1 = -3.25565818622400915405e-01_dp, &
      pS2 = 2.01212532134862925881e-01_dp, pS3 = -4.00555345006794114027e-02_dp, &
      pS4 = 7.91534994289814532176e-04_dp, pS5 = 3.47933107596021167570e-05_dp, &
      qS1 = -2.40339491173441421878e+00_dp, qS2 = 2.02094576023350569471e+00_dp, &
      qS3 = -6.88283971605453293030e-01_dp, qS4 = 7.70381505559019352791e-02_dp
    real(dp) :: z, p, q, r, w, s, c, df
    integer(i8) :: hx, ix
    hx = hiw(x)
    ix = iand(hx, 2147483647_i8)
    if (ix >= int(z'3FF00000', i8)) then
      if (ior(ix - int(z'3FF00000', i8), low(x)) == 0) then
        if (hx > 0) then
          res = 0.0_dp
        else
          res = pi + 2.0_dp * pio2_lo
        end if
      else
        res = ieee_value(1.0_dp, ieee_quiet_nan)
      end if
      return
    end if
    if (ix < int(z'3FE00000', i8)) then
      if (ix <= int(z'3C600000', i8)) then
        res = pio2_hi + pio2_lo; return
      end if
      z = x * x
      p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))))
      q = one + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)))
      r = p / q
      res = pio2_hi - (x - (pio2_lo - x * r))
    else if (hx < 0) then
      z = (one + x) * 0.5_dp
      p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))))
      q = one + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)))
      s = sqrt(z)
      r = p / q
      w = r * s - pio2_lo
      res = pi - 2.0_dp * (s + w)
    else
      z = (one - x) * 0.5_dp
      s = sqrt(z)
      df = set_low0(s)
      c = (z - df * df) / (s + df)
      p = z * (pS0 + z * (pS1 + z * (pS2 + z * (pS3 + z * (pS4 + z * pS5)))))
      q = one + z * (qS1 + z * (qS2 + z * (qS3 + z * qS4)))
      r = p / q
      w = r * s + c
      res = 2.0_dp * (df + w)
    end if
  end function fd_acos

  ! fdlibm s_atan.c (atan), for the projected-area alignment search. The huge+x
  ! inexact-raising trick for |x| < 2^-27 is dropped (the value is just x).
  real(dp) function fd_atan(x_in) result(res)
    real(dp), intent(in) :: x_in
    real(dp), parameter :: one = 1.0_dp, &
      atanhi(0:3) = [4.63647609000806093515e-01_dp, 7.85398163397448278999e-01_dp, &
                     9.82793723247329054082e-01_dp, 1.57079632679489655800e+00_dp], &
      atanlo(0:3) = [2.26987774529616870924e-17_dp, 3.06161699786838301793e-17_dp, &
                     1.39033110312309984516e-17_dp, 6.12323399573676603587e-17_dp], &
      aT0 = 3.33333333333329318027e-01_dp, aT1 = -1.99999999998764832476e-01_dp, &
      aT2 = 1.42857142725034663711e-01_dp, aT3 = -1.11111104054623557880e-01_dp, &
      aT4 = 9.09088713343650656196e-02_dp, aT5 = -7.69187620504482999495e-02_dp, &
      aT6 = 6.66107313738753120669e-02_dp, aT7 = -5.83357013379057348645e-02_dp, &
      aT8 = 4.97687799461593236017e-02_dp, aT9 = -3.65315727442169155270e-02_dp, &
      aT10 = 1.62858201153657823623e-02_dp
    real(dp) :: x, w, s1, s2, z
    integer(i8) :: hx, ix
    integer :: id
    x = x_in
    hx = hiw(x)
    ix = iand(hx, 2147483647_i8)
    if (ix >= int(z'44100000', i8)) then          ! |x| >= 2^66
      if (ix > int(z'7FF00000', i8) .or. (ix == int(z'7FF00000', i8) .and. low(x) /= 0)) then
        res = x + x; return                       ! NaN
      end if
      if (hx > 0) then
        res = atanhi(3) + atanlo(3)
      else
        res = -atanhi(3) - atanlo(3)
      end if
      return
    end if
    if (ix < int(z'3FDC0000', i8)) then           ! |x| < 0.4375
      if (ix < int(z'3E400000', i8)) then         ! |x| < 2^-27
        res = x; return
      end if
      id = -1
    else
      x = abs(x)
      if (ix < int(z'3FF30000', i8)) then         ! |x| < 1.1875
        if (ix < int(z'3FE60000', i8)) then       ! 7/16 <= |x| < 11/16
          id = 0; x = (2.0_dp * x - one) / (2.0_dp + x)
        else                                      ! 11/16 <= |x| < 19/16
          id = 1; x = (x - one) / (x + one)
        end if
      else
        if (ix < int(z'40038000', i8)) then       ! |x| < 2.4375
          id = 2; x = (x - 1.5_dp) / (one + 1.5_dp * x)
        else                                      ! 2.4375 <= |x| < 2^66
          id = 3; x = -1.0_dp / x
        end if
      end if
    end if
    z = x * x
    w = z * z
    s1 = z * (aT0 + w * (aT2 + w * (aT4 + w * (aT6 + w * (aT8 + w * aT10)))))
    s2 = w * (aT1 + w * (aT3 + w * (aT5 + w * (aT7 + w * aT9))))
    if (id < 0) then
      res = x - x * (s1 + s2)
    else
      z = atanhi(id) - ((x * (s1 + s2) - atanlo(id)) - x)
      res = merge(-z, z, hx < 0)
    end if
  end function fd_atan

  ! fdlibm e_atan2.c (__ieee754_atan2): atan2(y, x), the signed angle of (x, y).
  real(dp) function fd_atan2(y, x) result(res)
    real(dp), intent(in) :: y, x
    real(dp), parameter :: tiny = 1.0e-300_dp, zero = 0.0_dp, &
      pi_o_4 = 7.8539816339744827900e-01_dp, pi_o_2 = 1.5707963267948965580e+00_dp, &
      pi = 3.1415926535897931160e+00_dp, pi_lo = 1.2246467991473531772e-16_dp
    real(dp) :: z
    integer(i8) :: hx, hy, ix, iy, lx, ly, k, m
    hx = hiw(x); lx = low(x); hy = hiw(y); ly = low(y)
    ix = iand(hx, 2147483647_i8); iy = iand(hy, 2147483647_i8)
    if (ix > int(z'7FF00000', i8) .or. (ix == int(z'7FF00000', i8) .and. lx /= 0) .or. &
        iy > int(z'7FF00000', i8) .or. (iy == int(z'7FF00000', i8) .and. ly /= 0)) then
      res = x + y; return                         ! x or y NaN
    end if
    if (ior(hx - int(z'3FF00000', i8), lx) == 0) then
      res = fd_atan(y); return                    ! x = 1.0
    end if
    m = merge(1_i8, 0_i8, hy < 0) + merge(2_i8, 0_i8, hx < 0)    ! sign(y) + 2 sign(x)
    if (ior(iy, ly) == 0) then                    ! y = 0
      select case (int(m))
      case (0, 1); res = y                        ! atan(+-0, +any) = +-0
      case (2);    res = pi + tiny                ! atan(+0, -any) = pi
      case default; res = -pi - tiny              ! atan(-0, -any) = -pi
      end select
      return
    end if
    if (ior(ix, lx) == 0) then                    ! x = 0
      res = merge(-pi_o_2 - tiny, pi_o_2 + tiny, hy < 0); return
    end if
    if (ix == int(z'7FF00000', i8)) then          ! x = +-inf
      if (iy == int(z'7FF00000', i8)) then
        select case (int(m))
        case (0); res = pi_o_4 + tiny
        case (1); res = -pi_o_4 - tiny
        case (2); res = 3.0_dp * pi_o_4 + tiny
        case default; res = -3.0_dp * pi_o_4 - tiny
        end select
      else
        select case (int(m))
        case (0); res = zero
        case (1); res = -zero
        case (2); res = pi + tiny
        case default; res = -pi - tiny
        end select
      end if
      return
    end if
    if (iy == int(z'7FF00000', i8)) then          ! y = +-inf
      res = merge(-pi_o_2 - tiny, pi_o_2 + tiny, hy < 0); return
    end if
    k = shifta(iy - ix, 20)                       ! compare exponents
    if (k > 60) then                              ! |y/x| > 2^60
      z = pi_o_2 + 0.5_dp * pi_lo
      m = iand(m, 1_i8)
    else if (hx < 0 .and. k < -60) then           ! 0 > y/x > -2^-60
      z = 0.0_dp
    else
      z = fd_atan(abs(y / x))
    end if
    select case (int(m))
    case (0); res = z
    case (1); res = -z
    case (2); res = pi - (z - pi_lo)
    case default; res = (z - pi_lo) - pi
    end select
  end function fd_atan2

  ! Math.hypot(x, y, z) as implemented in V8 (src/builtins/math.tq): scale by the
  ! largest magnitude, Kahan-compensated sum of squares. Finite arguments only.
  pure real(dp) function js_hypot3(x, y, z) result(res)
    real(dp), intent(in) :: x, y, z
    real(dp) :: a(3), mx, sm, comp, n, summand, prelim
    integer :: i
    a = [abs(x), abs(y), abs(z)]
    mx = 0.0_dp
    do i = 1, 3
      if (a(i) > mx) mx = a(i)
    end do
    if (mx == 0.0_dp) then
      res = 0.0_dp; return
    end if
    sm = 0.0_dp; comp = 0.0_dp
    do i = 1, 3
      n = a(i) / mx
      summand = n * n - comp
      prelim = sm + summand
      comp = (prelim - sm) - summand
      sm = prelim
    end do
    res = sqrt(sm) * mx
  end function js_hypot3

end module ff_fdlibm
