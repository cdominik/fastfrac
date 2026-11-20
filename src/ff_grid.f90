! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Spatial hash grid for overlap tests. Cells are cubes of side `cell`; only
! occupied cells are stored (open addressing, linear probing), so the grid
! works at any extent, e.g. for long low-Df aggregates. Points are kept in
! per-cell linked lists (head per cell, nxt per point); the order within a
! cell does not matter for any query.
module ff_grid
  use ff_kinds, only: dp, i8
  use ff_jkr, only: jkr_ceq, jkr_cd2
  implicit none
  private
  ! Overlap tolerance, relative to the contact distance: centres closer than (1 - 1e-9) times
  ! the contact distance count as overlapping. The contact distance is r_i + r_j, or the JKR
  ! equilibrium distance d_eq when --jkr-d0 is set (ff_jkr; d0 = 0 gives the plain sum
  ! bit-identically). Exactly constructed contacts are accurate to ~1e-11 even at
  ! N = 1e8, so they pass; any accepted overlap is below 1e-9.
  real(dp), parameter, public :: OV_REL2 = 1.0_dp - 2.0e-9_dp      ! (1 - 1e-9)^2
  public :: grid_t, grid_init, grid_insert, grid_overlaps_mono, grid_free, grid_cell_slot, grid_head, &
            grid_insert_r, grid_overlaps_r, grid_mark, GRID_CELL

  real(dp), parameter :: GRID_CELL = 4.0_dp   ! cell size used by the builder

  ! One slot = packed cell key and list head side by side (one cache line per probe).
  type :: slot_t
    integer(i8) :: key = 0
    integer(i8) :: head = 0                       ! first point (entry) in the cell, 0 = slot empty
  end type slot_t

  type :: grid_t
    real(dp) :: cell = 2.0_dp
    integer(i8) :: tsize = 0      ! table size (power of 2); 64-bit: > 2**30 cells for N ~ 1e9
    integer(i8) :: nused = 0      ! occupied cells
    integer(i8) :: mask = 0
    type(slot_t), allocatable :: slot(:)
    integer, allocatable :: nxt(:)                ! next point in the same cell, 0 = end
    ! Polydisperse mode (grid_insert_r / grid_overlaps_r): each sphere is registered in
    ! every cell its bounding box touches; a cell's list holds entries (point, next entry),
    ! slot%head is then the first entry. Do not mix with grid_insert / grid_overlaps_mono.
    integer(i8) :: nent = 0
    integer, allocatable :: eid(:)
    integer(i8), allocatable :: enx(:)
  end type grid_t

  integer(i8), parameter :: KOFF = 1048576_i8        ! 2**20: cell indices -2**20 ... 2**20-1
  integer(i8), parameter :: KMASK = 2097151_i8       ! 21 bits per coordinate

contains

  subroutine grid_init(g, cell, npts)
    type(grid_t), intent(out) :: g
    real(dp), intent(in) :: cell
    integer, intent(in) :: npts          ! maximum number of points
    g%cell = cell
    call alloc_table(g, 1024_i8)
    allocate(g%nxt(max(1, npts)))
    g%nxt = 0
  end subroutine grid_init

  subroutine grid_free(g)
    type(grid_t), intent(inout) :: g
    if (allocated(g%slot)) deallocate(g%slot)
    if (allocated(g%nxt)) deallocate(g%nxt)
    if (allocated(g%eid)) deallocate(g%eid)
    if (allocated(g%enx)) deallocate(g%enx)
    g%tsize = 0; g%nused = 0; g%nent = 0
  end subroutine grid_free

  subroutine alloc_table(g, n)
    type(grid_t), intent(inout) :: g
    integer(i8), intent(in) :: n
    if (allocated(g%slot)) deallocate(g%slot)
    allocate(g%slot(n))
    g%tsize = n
    g%mask = n - 1
    g%nused = 0
  end subroutine alloc_table

  ! Packed key of a cell (21 bits per coordinate). Cell indices beyond +-2**20 (more than
  ! 4 million monomer radii from the origin with cell size 4) are an error.
  pure integer(i8) function cell_key(ix, iy, iz) result(k)
    integer, intent(in) :: ix, iy, iz
    if (abs(int(ix, i8)) >= KOFF .or. abs(int(iy, i8)) >= KOFF .or. abs(int(iz, i8)) >= KOFF) &
      error stop 'ff_grid: aggregate extends beyond 4e6 monomer radii'
    k = ior(ior(shiftl(int(ix, i8) + KOFF, 42), shiftl(int(iy, i8) + KOFF, 21)), int(iz, i8) + KOFF)
  end function cell_key

  pure integer(i8) function hash_slot(g, k) result(s)
    type(grid_t), intent(in) :: g
    integer(i8), intent(in) :: k
    integer(i8), parameter :: M32 = 4294967295_i8
    integer(i8) :: h, lo, hi
    lo = iand(k, M32); hi = shiftr(k, 32)
    h = ieor(mul32(lo, 2654435761_i8), mul32(ieor(hi, shiftr(lo, 16)), 2246822519_i8))
    h = ieor(h, shiftr(h, 15))
    s = iand(h, g%mask) + 1
  contains
    pure integer(i8) function mul32(x, y)
      integer(i8), intent(in) :: x, y
      mul32 = iand(x * iand(y, 65535_i8) + shiftl(iand(x * shiftr(y, 16), 65535_i8), 16), M32)
    end function mul32
  end function hash_slot

  ! Slot holding cell (ix,iy,iz), or 0 if the cell is empty.
  pure integer(i8) function find_slot(g, ix, iy, iz) result(s)
    type(grid_t), intent(in) :: g
    integer, intent(in) :: ix, iy, iz
    integer(i8) :: k
    k = cell_key(ix, iy, iz)
    s = hash_slot(g, k)
    do
      if (g%slot(s)%head == 0) then
        s = 0; return
      end if
      if (g%slot(s)%key == k) return
      s = s + 1
      if (s > g%tsize) s = 1
    end do
  end function find_slot

  ! Public: slot of cell (ix,iy,iz) (0 if empty); points: grid_head(g, slot), then nxt.
  pure integer(i8) function grid_cell_slot(g, ix, iy, iz) result(s)
    type(grid_t), intent(in) :: g
    integer, intent(in) :: ix, iy, iz
    s = find_slot(g, ix, iy, iz)
  end function grid_cell_slot

  integer(i8) function claim_slot(g, k) result(s)
    type(grid_t), intent(inout) :: g
    integer(i8), intent(in) :: k
    s = hash_slot(g, k)
    do
      if (g%slot(s)%head == 0) then
        g%slot(s)%key = k
        g%nused = g%nused + 1
        return
      end if
      if (g%slot(s)%key == k) return
      s = s + 1
      if (s > g%tsize) s = 1
    end do
  end function claim_slot

  ! Double the table and reinsert all cells (their point lists move with them).
  subroutine rehash(g)
    type(grid_t), intent(inout) :: g
    type(slot_t), allocatable :: old(:)
    integer(i8) :: s, t, n
    n = g%tsize
    call move_alloc(g%slot, old)
    call alloc_table(g, 2_i8 * n)
    do s = 1, n
      if (old(s)%head /= 0) then
        t = claim_slot(g, old(s)%key)
        g%slot(t)%head = old(s)%head
      end if
    end do
  end subroutine rehash

  ! (monodisperse grids only: the head is a point index)
  pure integer function grid_head(g, s)
    type(grid_t), intent(in) :: g
    integer(i8), intent(in) :: s
    grid_head = int(g%slot(s)%head)
  end function grid_head

  ! Mark cell (ix,iy,iz) as a member of a cell set (no point list; the head is a
  ! sentinel, so grid_cell_slot answers membership). Returns whether it was new.
  logical function grid_mark(g, ix, iy, iz) result(new)
    type(grid_t), intent(inout) :: g
    integer, intent(in) :: ix, iy, iz
    integer(i8) :: s
    if (2 * (g%nused + 1) > g%tsize) call rehash(g)
    s = claim_slot(g, cell_key(ix, iy, iz))
    new = g%slot(s)%head == 0
    if (new) g%slot(s)%head = -1_i8
  end function grid_mark

  elemental integer function cellidx(x, cell)
    real(dp), intent(in) :: x, cell
    cellidx = int(floor(x / cell))
  end function cellidx

  subroutine grid_insert(g, i, x, y, z)
    type(grid_t), intent(inout) :: g
    integer, intent(in) :: i
    real(dp), intent(in) :: x, y, z
    integer(i8) :: s
    integer, allocatable :: tmp(:)
    if (2 * (g%nused + 1) > g%tsize) call rehash(g)
    if (i > size(g%nxt)) then
      allocate(tmp(max(2 * size(g%nxt), i)))
      tmp = 0
      tmp(1:size(g%nxt)) = g%nxt
      call move_alloc(tmp, g%nxt)
    end if
    s = claim_slot(g, cell_key(cellidx(x, g%cell), cellidx(y, g%cell), cellidx(z, g%cell)))
    g%nxt(i) = int(g%slot(s)%head)
    g%slot(s)%head = i
  end subroutine grid_insert

  ! True if a unit sphere at (x,y,z) overlaps any point of the grid. Any cell size
  ! works; 4 (= twice the contact distance) needs at most 8 cells per test.
  ! (monodisperse test: squared centre distance < (2 - d0)^2 (1 - 1e-9)^2).
  ! pos(3,:) holds the points.
  logical function grid_overlaps_mono(g, pos, x, y, z) result(hit)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: pos(:, :)
    real(dp), intent(in) :: x, y, z
    integer :: x0, x1, y0, y1, z0, z1, a, b, c, j
    integer(i8) :: s
    real(dp) :: dx, dy, dz, ov2
    ov2 = jkr_cd2 * OV_REL2
    ! only the cells that intersect [p - 2, p + 2] (2 per axis for cell size 4)
    x0 = cellidx(x - 2.0_dp, g%cell); x1 = cellidx(x + 2.0_dp, g%cell)
    y0 = cellidx(y - 2.0_dp, g%cell); y1 = cellidx(y + 2.0_dp, g%cell)
    z0 = cellidx(z - 2.0_dp, g%cell); z1 = cellidx(z + 2.0_dp, g%cell)
    hit = .true.
    do a = x0, x1
      do b = y0, y1
        do c = z0, z1
          s = find_slot(g, a, b, c)
          if (s == 0) cycle
          j = int(g%slot(s)%head)
          do while (j /= 0)
            dx = pos(1, j) - x; dy = pos(2, j) - y; dz = pos(3, j) - z
            if (dx * dx + dy * dy + dz * dz < ov2) return
            j = g%nxt(j)
          end do
        end do
      end do
    end do
    hit = .false.
  end function grid_overlaps_mono

  ! Polydisperse: register sphere i (centre x,y,z, radius r) in every cell that its
  ! bounding box touches.
  subroutine grid_insert_r(g, i, x, y, z, r)
    type(grid_t), intent(inout) :: g
    integer, intent(in) :: i
    real(dp), intent(in) :: x, y, z, r
    integer :: a, b, c
    integer(i8) :: s, e
    integer, allocatable :: tmp(:)
    integer(i8), allocatable :: tmp8(:)
    do a = cellidx(x - r, g%cell), cellidx(x + r, g%cell)
      do b = cellidx(y - r, g%cell), cellidx(y + r, g%cell)
        do c = cellidx(z - r, g%cell), cellidx(z + r, g%cell)
          if (2 * (g%nused + 1) > g%tsize) call rehash(g)
          if (.not. allocated(g%eid)) then
            allocate(g%eid(1024), g%enx(1024))
          else if (g%nent == size(g%eid)) then
            allocate(tmp(2 * g%nent)); tmp(1:g%nent) = g%eid; call move_alloc(tmp, g%eid)
            allocate(tmp8(2 * g%nent)); tmp8(1:g%nent) = g%enx; call move_alloc(tmp8, g%enx)
          end if
          s = claim_slot(g, cell_key(a, b, c))
          g%nent = g%nent + 1; e = g%nent
          g%eid(e) = i; g%enx(e) = g%slot(s)%head
          g%slot(s)%head = e
        end do
      end do
    end do
  end subroutine grid_insert_r

  ! Polydisperse: true if a sphere of radius r at (x,y,z) overlaps any registered sphere
  ! (centre distance < (1 - 1e-9) d_eq(r, rad(j)), see OV_REL2; d_eq = the radius sum,
  ! or the JKR equilibrium distance when --jkr-d0 is set).
  logical function grid_overlaps_r(g, pos, rad, x, y, z, r) result(hit)
    type(grid_t), intent(in) :: g
    real(dp), intent(in) :: pos(:, :), rad(:)
    real(dp), intent(in) :: x, y, z, r
    integer :: a, b, c, j
    integer(i8) :: s, e
    real(dp) :: dx, dy, dz, rr
    hit = .true.
    do a = cellidx(x - r, g%cell), cellidx(x + r, g%cell)
      do b = cellidx(y - r, g%cell), cellidx(y + r, g%cell)
        do c = cellidx(z - r, g%cell), cellidx(z + r, g%cell)
          s = find_slot(g, a, b, c)
          if (s == 0) cycle
          e = g%slot(s)%head
          do while (e /= 0)
            j = g%eid(e)
            dx = pos(1, j) - x; dy = pos(2, j) - y; dz = pos(3, j) - z
            rr = jkr_ceq(r, rad(j))
            if (dx * dx + dy * dy + dz * dz < rr * rr * OV_REL2) return
            e = g%enx(e)
          end do
        end do
      end do
    end do
    hit = .false.
  end function grid_overlaps_r

end module ff_grid
