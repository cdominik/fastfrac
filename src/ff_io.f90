! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Output files.
!  - .npy (NumPy format 1.0): ASCII header that states dtype and byte order,
!    then raw data. Readable on any machine with numpy.load.
!  - coords.txt: "#" header lines, then columns  index radius x y z.
!  - run.txt: one "key = value" per line.
module ff_io
  use ff_kinds, only: dp, i4
  implicit none
  private
  public :: make_dir, write_npy_real2, write_npy_real1, write_coords_txt, kv_t, kv_add, write_kv

  type :: kv_t
    character(len=64), allocatable :: key(:)
    character(len=512), allocatable :: val(:)
    integer :: n = 0
  end type kv_t

  interface kv_add
    module procedure kv_add_s, kv_add_r, kv_add_i
  end interface kv_add

contains

  subroutine make_dir(path, ok)
    character(len=*), intent(in) :: path
    logical, intent(out) :: ok
    integer :: stat, cstat
    call execute_command_line('mkdir -p "' // trim(path) // '"', exitstat=stat, cmdstat=cstat)
    ok = (stat == 0 .and. cstat == 0)
  end subroutine make_dir

  ! '<' on little-endian machines, '>' on big-endian ones.
  character(len=1) function byte_order()
    character(len=1) :: c(4)
    c = transfer(1_i4, c)
    if (ichar(c(1)) == 1) then
      byte_order = '<'
    else
      byte_order = '>'
    end if
  end function byte_order

  subroutine write_npy_header(u, shape_str)
    integer, intent(in) :: u
    character(len=*), intent(in) :: shape_str
    character(len=:), allocatable :: dict
    integer :: total, hl
    dict = "{'descr': '" // byte_order() // "f8', 'fortran_order': False, 'shape': " // shape_str // ", }"
    total = 10 + len(dict) + 1
    total = ((total + 63) / 64) * 64
    hl = total - 10
    dict = dict // repeat(' ', hl - len(dict) - 1) // achar(10)
    write(u) char(147) // 'NUMPY' // achar(1) // achar(0) // achar(mod(hl, 256)) // achar(hl / 256)
    write(u) dict
  end subroutine write_npy_header

  ! a(m, n) in Fortran order is written as a C-order array of shape (n, m),
  ! e.g. pos(3, N) -> (N, 3).
  subroutine write_npy_real2(path, a, ok)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: a(:, :)
    logical, intent(out) :: ok
    integer :: u, ios
    character(len=64) :: s
    write(s, '(a,i0,a,i0,a)') '(', size(a, 2), ', ', size(a, 1), ')'
    open(newunit=u, file=path, access='stream', form='unformatted', status='replace', iostat=ios)
    ok = (ios == 0)
    if (.not. ok) return
    call write_npy_header(u, trim(s))
    write(u) a
    close(u)
  end subroutine write_npy_real2

  subroutine write_npy_real1(path, a, ok)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: a(:)
    logical, intent(out) :: ok
    integer :: u, ios
    character(len=64) :: s
    write(s, '(a,i0,a)') '(', size(a), ',)'
    open(newunit=u, file=path, access='stream', form='unformatted', status='replace', iostat=ios)
    ok = (ios == 0)
    if (.not. ok) return
    call write_npy_header(u, trim(s))
    write(u) a
    close(u)
  end subroutine write_npy_real1

  ! Columns: index (1-based) radius x y z. header: lines written after "# ".
  subroutine write_coords_txt(path, header, pos, rad, ok)
    character(len=*), intent(in) :: path
    type(kv_t), intent(in) :: header
    real(dp), intent(in) :: pos(:, :), rad(:)
    logical, intent(out) :: ok
    integer :: u, ios, i
    open(newunit=u, file=path, status='replace', action='write', iostat=ios)
    ok = (ios == 0)
    if (.not. ok) return
    do i = 1, header%n
      write(u, '(a)') '# ' // trim(header%key(i)) // ' = ' // trim(header%val(i))
    end do
    write(u, '(a)') '# columns: index radius x y z  (units of the monomer radius a)'
    do i = 1, size(pos, 2)
      write(u, '(i0,4(1x,es24.16e3))') i, rad(i), pos(1, i), pos(2, i), pos(3, i)
    end do
    close(u)
  end subroutine write_coords_txt

  subroutine kv_grow(kv)
    type(kv_t), intent(inout) :: kv
    character(len=64), allocatable :: k2(:)
    character(len=512), allocatable :: v2(:)
    integer :: m
    if (.not. allocated(kv%key)) then
      allocate(kv%key(32), kv%val(32))
      return
    end if
    if (kv%n < size(kv%key)) return
    m = 2 * size(kv%key)
    allocate(k2(m), v2(m))
    k2(1:kv%n) = kv%key(1:kv%n); v2(1:kv%n) = kv%val(1:kv%n)
    call move_alloc(k2, kv%key); call move_alloc(v2, kv%val)
  end subroutine kv_grow

  subroutine kv_add_s(kv, key, val)
    type(kv_t), intent(inout) :: kv
    character(len=*), intent(in) :: key, val
    call kv_grow(kv)
    kv%n = kv%n + 1
    kv%key(kv%n) = key; kv%val(kv%n) = val
  end subroutine kv_add_s

  subroutine kv_add_r(kv, key, val)
    type(kv_t), intent(inout) :: kv
    character(len=*), intent(in) :: key
    real(dp), intent(in) :: val
    character(len=40) :: s
    write(s, '(es24.16e3)') val
    call kv_add_s(kv, key, trim(adjustl(s)))
  end subroutine kv_add_r

  subroutine kv_add_i(kv, key, val)
    type(kv_t), intent(inout) :: kv
    character(len=*), intent(in) :: key
    integer, intent(in) :: val
    character(len=24) :: s
    write(s, '(i0)') val
    call kv_add_s(kv, key, trim(s))
  end subroutine kv_add_i

  subroutine write_kv(path, kv, ok)
    character(len=*), intent(in) :: path
    type(kv_t), intent(in) :: kv
    logical, intent(out) :: ok
    integer :: u, ios, i
    open(newunit=u, file=path, status='replace', action='write', iostat=ios)
    ok = (ios == 0)
    if (.not. ok) return
    do i = 1, kv%n
      write(u, '(a)') trim(kv%key(i)) // ' = ' // trim(kv%val(i))
    end do
    close(u)
  end subroutine write_kv

end module ff_io
