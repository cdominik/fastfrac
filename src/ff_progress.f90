! FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
!
! Progress lines on stdout for the GUI and the terminal:
!   PROGRESS <done> <total> | <text>     the bar: done out of total units
!   STAGE <text>                         a step without a bar (e.g. writing files)
! Thread-safe (critical section); tick() is rate-limited and called often.
module ff_progress
  use, intrinsic :: iso_fortran_env, only: output_unit
  use ff_kinds, only: i8
  use, intrinsic :: iso_c_binding, only: c_int
  implicit none
  private
  public :: prog_on, prog_report, prog_stage, prog_tick, prog_ctx, prog_ctx_clear

  logical, public :: prog_enabled = .false.
  ! stdout a terminal: one updating line (carriage return) instead of a line per report;
  ! a pipe (the viewer) gets the machine-readable lines unchanged.
  logical :: tty = .false., tty_known = .false., tty_open = .false.
  interface
    integer(c_int) function c_isatty(fd) bind(C, name='isatty')
      import :: c_int
      integer(c_int), value :: fd
    end function c_isatty
  end interface
  integer(i8) :: t_last = 0, rate = 1
  ! context of the merge that is running in serial mode (set by the CCA driver)
  logical :: ctx_on = .false.
  integer(i8) :: ctx_done = 0, ctx_total = 1, ctx_n = 0
  integer :: ctx_round = 0, ctx_rounds = 0, ctx_pair = 0, ctx_npair = 0

contains

  subroutine prog_on(on)
    logical, intent(in) :: on
    prog_enabled = on
    call system_clock(t_last, rate)
  end subroutine prog_on

  subroutine prog_report(done, total, text)
    integer(i8), intent(in) :: done, total
    character(len=*), intent(in) :: text
    character(len=120) :: line
    if (.not. prog_enabled) return
    !$omp critical (ff_progress_out)
    if (.not. tty_known) then
      tty = c_isatty(1_c_int) /= 0; tty_known = .true.
    end if
    if (tty) then
      write(line, '(f5.1,a,a)') 100.0 * real(done) / real(max(total, 1_i8)), ' %  ', text
      write(output_unit, '(a,a,a)', advance='no') achar(13), line(1:110), achar(27) // '[K'
      tty_open = .true.
    else
      write(output_unit, '(a,i0,1x,i0,a,a)') 'PROGRESS ', done, total, ' | ', text
    end if
    flush(output_unit)
    call system_clock(t_last)
    !$omp end critical (ff_progress_out)
  end subroutine prog_report

  subroutine prog_stage(text)
    character(len=*), intent(in) :: text
    if (.not. prog_enabled) return
    !$omp critical (ff_progress_out)
    if (tty_open) then
      write(output_unit, '(a)') ''             ! finish the updating line
      tty_open = .false.
    end if
    write(output_unit, '(a,a)') 'STAGE ', text
    flush(output_unit)
    !$omp end critical (ff_progress_out)
  end subroutine prog_stage

  ! Merge in serial mode: remember where we are, for tick().
  subroutine prog_ctx(done, total, round, rounds, pair, npair, nmono)
    integer(i8), intent(in) :: done, total, nmono
    integer, intent(in) :: round, rounds, pair, npair
    ctx_on = .true.; ctx_done = done; ctx_total = total; ctx_n = nmono
    ctx_round = round; ctx_rounds = rounds; ctx_pair = pair; ctx_npair = npair
  end subroutine prog_ctx

  subroutine prog_ctx_clear()
    ctx_on = .false.
  end subroutine prog_ctx_clear

  ! Called after each batch of contact attempts: report at most every 1.5 s.
  subroutine prog_tick(attempts, relax)
    integer, intent(in) :: attempts, relax
    integer(i8) :: now
    character(len=200) :: s
    if (.not. (prog_enabled .and. ctx_on)) return
    call system_clock(now)
    if (real(now - t_last) / real(rate) < 1.5) return
    write(s, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)') 'round ', ctx_round, ' / ', ctx_rounds, ' · merge ', ctx_pair, &
         ' / ', ctx_npair, ' · ', ctx_n, ' monomers · ', attempts, ' attempts'
    if (relax > 0) write(s, '(a,a,i0,a)') trim(s), ' (relaxation ', relax, ')'
    call prog_report(ctx_done, ctx_total, trim(s))
  end subroutine prog_tick

end module ff_progress
