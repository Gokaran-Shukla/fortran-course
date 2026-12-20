! ---------------- Fortran Mastery test harness ----------------
module check_mod
    use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64, output_unit
    implicit none
    private
    public :: check, check_eq, check_close, check_done

    integer, save :: npass_ = 0, nfail_ = 0

    !> check_eq(label, got, expected): exact comparison of integers, logicals, strings or integer arrays
    interface check_eq
        module procedure eq_i32, eq_i64, eq_log, eq_str, eq_i32_1d
    end interface check_eq

    !> check_close(label, got, expected, tol): |got - expected| <= tol (arrays: largest difference)
    interface check_close
        module procedure close_r64, close_r32, close_r64_1d, close_r64_2d, close_c64
    end interface check_close

contains

    subroutine report(ok, label, msg)
        logical, intent(in) :: ok
        character(*), intent(in) :: label, msg
        if (ok) then
            npass_ = npass_ + 1
            write (output_unit, '(/,a,a)') '@@CM:PASS@@', label
        else
            nfail_ = nfail_ + 1
            write (output_unit, '(/,a,a,a,a)') '@@CM:FAIL@@', label, '@@', msg
        end if
        flush (output_unit)
    end subroutine report

    subroutine check(label, cond)
        character(*), intent(in) :: label
        logical, intent(in) :: cond
        call report(cond, label, 'condition is false')
    end subroutine check

    subroutine eq_i32(label, got, expected)
        character(*), intent(in) :: label
        integer(int32), intent(in) :: got, expected
        character(80) :: m
        write (m, '(a,i0,a,i0)') 'got ', got, ', expected ', expected
        call report(got == expected, label, trim(m))
    end subroutine eq_i32

    subroutine eq_i64(label, got, expected)
        character(*), intent(in) :: label
        integer(int64), intent(in) :: got, expected
        character(80) :: m
        write (m, '(a,i0,a,i0)') 'got ', got, ', expected ', expected
        call report(got == expected, label, trim(m))
    end subroutine eq_i64

    subroutine eq_log(label, got, expected)
        character(*), intent(in) :: label
        logical, intent(in) :: got, expected
        character(40) :: m
        write (m, '(a,l1,a,l1)') 'got ', got, ', expected ', expected
        call report(got .eqv. expected, label, trim(m))
    end subroutine eq_log

    subroutine eq_str(label, got, expected)
        character(*), intent(in) :: label, got, expected
        call report(got == expected .and. len(got) == len(expected), label, &
                    'got "' // got // '", expected "' // expected // '"')
    end subroutine eq_str

    subroutine eq_i32_1d(label, got, expected)
        character(*), intent(in) :: label
        integer(int32), intent(in) :: got(:), expected(:)
        character(200) :: m
        integer :: i
        if (size(got) /= size(expected)) then
            write (m, '(a,i0,a,i0)') 'size ', size(got), ', expected size ', size(expected)
            call report(.false., label, trim(m))
            return
        end if
        do i = 1, size(got)
            if (got(i) /= expected(i)) then
                write (m, '(a,i0,a,i0,a,i0)') 'element ', i, ' is ', got(i), ', expected ', expected(i)
                call report(.false., label, trim(m))
                return
            end if
        end do
        call report(.true., label, '')
    end subroutine eq_i32_1d

    subroutine close_r64(label, got, expected, tol)
        character(*), intent(in) :: label
        real(real64), intent(in) :: got, expected, tol
        character(100) :: m
        write (m, '(a,g0.12,a,g0.12)') 'got ', got, ', expected ', expected
        call report(abs(got - expected) <= tol, label, trim(m))
    end subroutine close_r64

    subroutine close_r32(label, got, expected, tol)
        character(*), intent(in) :: label
        real(real32), intent(in) :: got, expected, tol
        character(100) :: m
        write (m, '(a,g0.8,a,g0.8)') 'got ', got, ', expected ', expected
        call report(abs(got - expected) <= tol, label, trim(m))
    end subroutine close_r32

    subroutine close_c64(label, got, expected, tol)
        character(*), intent(in) :: label
        complex(real64), intent(in) :: got, expected
        real(real64), intent(in) :: tol
        character(140) :: m
        write (m, '(a,2g0.10,a,2g0.10)') 'got ', got, ', expected ', expected
        call report(abs(got - expected) <= tol, label, trim(m))
    end subroutine close_c64

    subroutine close_r64_1d(label, got, expected, tol)
        character(*), intent(in) :: label
        real(real64), intent(in) :: got(:), expected(:), tol
        character(120) :: m
        if (size(got) /= size(expected)) then
            write (m, '(a,i0,a,i0)') 'size ', size(got), ', expected size ', size(expected)
            call report(.false., label, trim(m))
            return
        end if
        write (m, '(a,g0.6)') 'largest difference ', maxval(abs(got - expected))
        call report(all(abs(got - expected) <= tol), label, trim(m))
    end subroutine close_r64_1d

    subroutine close_r64_2d(label, got, expected, tol)
        character(*), intent(in) :: label
        real(real64), intent(in) :: got(:, :), expected(:, :), tol
        character(120) :: m
        if (any(shape(got) /= shape(expected))) then
            call report(.false., label, 'shapes differ')
            return
        end if
        write (m, '(a,g0.6)') 'largest difference ', maxval(abs(got - expected))
        call report(all(abs(got - expected) <= tol), label, trim(m))
    end subroutine close_r64_2d

    subroutine check_done()
        write (output_unit, '(/,a,i0,a,i0)') '@@CM:END@@', npass_, '/', npass_ + nfail_
        flush (output_unit)
        if (nfail_ /= 0) error stop 1
    end subroutine check_done

end module check_mod
! ---------------- end of harness ----------------
