! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
! Compare ff_fdlibm with V8 results from tests/fdlibm_cases.js (bit patterns).
program fdlibm_check
  use ff_kinds, only: dp, i8
  use ff_fdlibm, only: fd_sin, fd_cos, fd_pow, fd_acos, fd_atan2, js_hypot3
  implicit none
  character(len=256) :: line, fname
  character(len=1) :: t
  character(len=32) :: ha, hb, hc, hv
  integer(i8) :: ia, ib, ic, iv
  real(dp) :: a, b, cc, v, w
  integer :: u, ios, n(6), d(6), k
  n = 0; d = 0
  call get_command_argument(1, fname)
  open(newunit=u, file=trim(fname), status='old')
  do
    read(u, '(a)', iostat=ios) line
    if (ios /= 0) exit
    t = line(1:1)
    if (t == 'h') then
      read(line(3:), *) ha, hb, hc, hv
      ia = hex64(ha); ib = hex64(hb); ic = hex64(hc); iv = hex64(hv)
      a = transfer(ia, 1.0_dp); b = transfer(ib, 1.0_dp); cc = transfer(ic, 1.0_dp); v = transfer(iv, 1.0_dp)
      w = js_hypot3(a, b, cc); k = 5
    else if (t == 'p' .or. t == 't') then
      read(line(3:), *) ha, hb, hv
      ia = hex64(ha); ib = hex64(hb); iv = hex64(hv)
      a = transfer(ia, 1.0_dp); b = transfer(ib, 1.0_dp); v = transfer(iv, 1.0_dp)
      if (t == 'p') then
        w = fd_pow(a, b); k = 3
      else
        w = fd_atan2(a, b); k = 6
      end if
    else
      b = 0.0_dp
      read(line(3:), *) ha, hv
      ia = hex64(ha); iv = hex64(hv)
      a = transfer(ia, 1.0_dp); v = transfer(iv, 1.0_dp)
      if (t == 'c') then
        w = fd_cos(a); k = 1
      else if (t == 'a') then
        w = fd_acos(a); k = 4
      else
        w = fd_sin(a); k = 2
      end if
    end if
    n(k) = n(k) + 1
    if (transfer(w, 0_i8) /= transfer(v, 0_i8) .and. .not. (w /= w .and. v /= v)) then
      d(k) = d(k) + 1
      if (d(k) <= 3) print '(a,1x,a,1x,es25.17,1x,es25.17,a,es25.17,a,es25.17)', 'DIFF', t, a, b, ' v8=', v, ' ff=', w
    end if
  end do
  print '(6(a,i0,a,i0),a)', 'cos ', d(1), '/', n(1), ', sin ', d(2), '/', n(2), &
        ', pow ', d(3), '/', n(3), ', acos ', d(4), '/', n(4), ', hypot ', d(5), '/', n(5), &
        ', atan2 ', d(6), '/', n(6), ' differ'
  if (sum(d) > 0) error stop 1
contains

  ! 64-bit pattern from 16 hex digits, assembled bit by bit (a Z edit descriptor into a signed
  ! integer is out of range for patterns with the top bit set: gfortran wraps, other compilers stop)
  integer(i8) function hex64(h) result(r)
    character(len=*), intent(in) :: h
    integer :: k, c, v
    r = 0_i8
    do k = 1, len_trim(h)
      c = iachar(h(k:k))
      if (c >= 48 .and. c <= 57) then
        v = c - 48
      else if (c >= 97 .and. c <= 102) then
        v = c - 87
      else if (c >= 65 .and. c <= 70) then
        v = c - 55
      else
        cycle
      end if
      r = ior(ishft(r, 4), int(v, i8))
    end do
  end function hex64

end program fdlibm_check
