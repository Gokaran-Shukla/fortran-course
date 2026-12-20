---
title: Generic Programming
part: Part II · Modern Fortran
focus: ★★☆ Important
time: 6 h
summary: Writing code once for many types, kinds and ranks. Generic interfaces revisited and their resolution rules; elemental procedures for rank genericity; assumed-rank arrays with select rank; kind-generic code with a single working-precision parameter; templates by preprocessor and include files (cpp, fypp) as used by the Fortran standard library; unlimited polymorphism as run-time genericity; where the language is going (Fortran 2023 typeof, the planned templates). Project: a string-keyed hash table storing integers, reals and strings, with a generic set/get interface, open addressing and automatic resizing.
---

C++ has templates and Julia has multiple dispatch; Fortran's generic programming tools are more modest but cover most needs of numerical code. This module surveys them, from compile-time generic interfaces to run-time polymorphism, and shows the techniques that real libraries use to avoid writing the same routine twelve times.

## 12.1 Generic interfaces: the resolution rules

A generic name or operator (Modules 8 and 9) can have any number of specific procedures. A call is resolved **at compile time** using the **type, kind and rank** of the actual arguments (and, for keyword arguments, their names). Two specifics are ambiguous, and rejected, if some call could match both. In practice:

- Specifics may differ in the type, kind or rank of at least one non-optional argument in the same position, or by having a required argument with a name the other lacks.
- Return type alone **can't** distinguish specifics: `function f(x) result(r)` returning `real` and another returning `integer` for the same argument types are ambiguous.
- A `class(parent)` argument matches all extensions, so a specific for `class(shape_t)` and one for `class(circle_t)` are ambiguous. (`type(circle_t)` vs `type(rectangle_t)` is fine.)

## 12.2 Rank genericity: elemental procedures

The simplest generic programming in Fortran is free: an **elemental** procedure written for scalars works on arrays of any rank and shape (Module 4). Whenever an operation is element-by-element, write it as `elemental`:

```fortran
module smooth_step
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    elemental real(dp) function smoothstep(x, x0, x1)       ! 0 below x0, 1 above x1, smooth between
        real(dp), intent(in) :: x, x0, x1
        real(dp) :: t
        t = min(max((x - x0) / (x1 - x0), 0.0_dp), 1.0_dp)
        smoothstep = t * t * (3.0_dp - 2.0_dp * t)
    end function smoothstep
end module smooth_step

program elemental_ranks
    use smooth_step
    implicit none
    real(dp) :: grid(2, 3)
    integer :: i
    print '(a, f6.3)', 'scalar: ', smoothstep(0.5_dp, 0.0_dp, 1.0_dp)
    print '(a, 5f7.3)', 'vector: ', smoothstep([(0.25_dp * i, i = 0, 4)], 0.0_dp, 1.0_dp)
    grid = reshape([(0.2_dp * i, i = 0, 5)], [2, 3])
    grid = smoothstep(grid, 0.2_dp, 0.8_dp)                   ! rank 2, with scalar arguments broadcast
    print '(a, 6f7.3)', 'matrix: ', grid
end program elemental_ranks
```

## 12.3 Assumed-rank arrays and select rank

Some operations aren't element-wise but still make sense for any rank: printing a summary, writing an array to a file, passing to C. An **assumed-rank** dummy argument, `dimension(..)`, accepts arrays of any rank (and scalars). Inside, `rank(x)` and `shape(x)` are available, and `select rank` gives access to the elements:

```fortran
module summaries
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine summarise(x, label)
        real(dp), intent(in) :: x(..)                 ! any rank, including a scalar (rank 0)
        character(len=*), intent(in) :: label
        write (*, '(a, a, i0, a)', advance='no') label, ': rank ', rank(x), ', shape ['
        if (rank(x) > 0) write (*, '(*(i0, :, ", "))', advance='no') shape(x)
        write (*, '(a)', advance='no') ']'
        select rank (x)
        rank (0)
            print '(a, f8.3)', ', value ', x
        rank (1)
            print '(a, f8.3)', ', sum ', sum(x)
        rank (2)
            print '(a, f8.3, a, f8.3)', ', sum ', sum(x), ', trace ', trace(x)
        rank default
            print '(a)', ', (no summary for this rank)'
        end select
    end subroutine summarise

    pure real(dp) function trace(a)
        real(dp), intent(in) :: a(:, :)
        integer :: i
        trace = sum([(a(i, i), i = 1, min(size(a, 1), size(a, 2)))])
    end function trace
end module summaries

program assumed_rank
    use summaries
    implicit none
    real(dp) :: s = 2.5_dp, v(4) = 1.0_dp, m(3, 3) = 2.0_dp, t(2, 2, 2) = 0.0_dp
    call summarise(s, 's')
    call summarise(v, 'v')
    call summarise(m, 'm')
    call summarise(t, 't')
end program assumed_rank
```

Assumed-rank arrays were introduced mainly for C interoperability (Module 20), where a C function receives a descriptor for an array of any rank, but they're also useful for rank-agnostic utilities like this one. The `'(*(i0, :, ", "))'` format repeats its group as often as needed (`*`), and the colon stops output when the data run out, so no trailing comma is printed.

## 12.4 Kind genericity

Most numerical codes pick **one** working precision and write every literal and declaration in terms of it:

```fortran norun
module kinds
    use, intrinsic :: iso_fortran_env, only: real32, real64, real128
    implicit none
    integer, parameter :: wp = real64        ! change here to run the whole code in another precision
end module kinds
```

That's genericity over kind by **recompilation**, and it covers most needs. When a library must offer several precisions at once (like LAPACK's `s`, `d`, `c` and `z` routines), it needs one specific per kind behind a generic name, and the bodies are usually identical except for the kind. Writing them by hand invites copy-paste errors, so libraries generate them.

## 12.5 Templates by preprocessing

The standard way to write a routine once for many kinds is a **preprocessor**:

- **cpp/fpp**: compile with `-cpp` (or name files `.F90` with a capital F), and `#include` the same body several times with different `#define`s.
- **fypp**: a Python-powered Fortran preprocessor used by the Fortran standard library (stdlib), with loops over kinds and types.

A fypp template for a `mean` function over several real kinds looks like this:

```fortran norun
#:set KINDS = ['sp', 'dp', 'qp']
module stats_mean
    use kinds, only: sp, dp, qp
    implicit none
    interface mean
    #:for k in KINDS
        module procedure mean_${k}$
    #:endfor
    end interface
contains
#:for k in KINDS
    pure real(${k}$) function mean_${k}$(x)
        real(${k}$), intent(in) :: x(:)
        mean_${k}$ = sum(x) / size(x)
    end function mean_${k}$
#:endfor
end module stats_mean
```

Running `fypp stats_mean.fypp stats_mean.f90` expands this into three specifics and the generic interface. The build tools of Module 19 (fpm, CMake) can run fypp automatically. The browser runner compiles a single file without a preprocessor, so the examples here write the specifics out.

:::quiz single
A generic interface `norm` has two specifics, `norm_sp(x)` with `real(real32) :: x(:)` and `norm_dp(x)` with `real(real64) :: x(:)`. Which call is ambiguous?
- [ ] `norm([1.0, 2.0])`
- [ ] `norm([1.0d0, 2.0d0])`
- [x] None of them: the kinds of the arguments always determine the specific
- [ ] Any call, because both specifics return a real
> Kind is part of the resolution rules, so specifics differing only in argument kind are distinguishable. Return types play no role in resolution.
:::

:::quiz multi
Which pairs of specific procedures can coexist under one generic name?
- [x] `f(x)` with `real(real32) :: x` and `f(x)` with `real(real64) :: x`
- [x] `f(x)` with `real :: x(:)` and `f(x)` with `real :: x(:, :)`
- [ ] Two functions `f(x)`, both with `real :: x`, one returning `integer` and one returning `real`
- [ ] `f(s)` with `class(shape_t) :: s` and `f(s)` with `class(circle_t) :: s`, where `circle_t` extends `shape_t`
- [x] `f(x)` with `integer :: x` and `f(x)` with `character(len=*) :: x`
> Type, kind and rank distinguish specifics; result types don't. A `class(shape_t)` argument also accepts every `circle_t`, so the last-but-one pair is ambiguous.
:::

## 12.6 Run-time genericity: class(*)

Generic interfaces pick an implementation at **compile time**. When the type isn't known until run time (a container of mixed values, a configuration entry that may be a number or a string), use unlimited polymorphism, `class(*)`, with `select type` (Module 10). The module project combines both: a generic `set`/`get` interface for convenience at compile time, and `class(*)` storage inside.

## 12.7 Where Fortran is going

- **Fortran 2023** adds `typeof` and `classof`, to declare a variable with the same type as another (`typeof(x) :: tmp`), which helps write type-agnostic code inside generic bodies.
- The next standard (informally Fortran 202Y) is planned to include **templates**: true compile-time generic programming with `template`/`instantiate`, much like C++ templates or Ada generics. Until compilers implement it, preprocessors remain the practical solution.

:::exercise A kind-generic mean and variance
In a module `stats`, provide generic functions `mean(x)` and `variance(x)` (sample variance, divide by n − 1; 0 for n < 2) that work for `real(real32)`, `real(real64)` and **default integer** arrays. The real versions return a real of the same kind; the integer versions return `real(real64)`. Compute the variance with the two-pass formula Σ(xᵢ − x̄)²/(n − 1).

```fortran starter
module stats
    use, intrinsic :: iso_fortran_env, only: real32, real64
    implicit none
    private
    public :: mean, variance, real32, real64
contains
    pure real(real64) function mean(x)
        real(real64), intent(in) :: x(:)
        mean = x(1)
    end function mean

    pure real(real64) function variance(x)
        real(real64), intent(in) :: x(:)
        variance = x(1)
    end function variance
end module stats
```

```fortran solution
module stats
    use, intrinsic :: iso_fortran_env, only: real32, real64
    implicit none
    private
    public :: mean, variance, real32, real64

    interface mean
        module procedure mean_r32, mean_r64, mean_int
    end interface
    interface variance
        module procedure var_r32, var_r64, var_int
    end interface

contains
    pure real(real32) function mean_r32(x)
        real(real32), intent(in) :: x(:)
        mean_r32 = sum(x) / real(size(x), real32)
    end function mean_r32

    pure real(real64) function mean_r64(x)
        real(real64), intent(in) :: x(:)
        mean_r64 = sum(x) / real(size(x), real64)
    end function mean_r64

    pure real(real64) function mean_int(x)
        integer, intent(in) :: x(:)
        mean_int = mean_r64(real(x, real64))
    end function mean_int

    pure real(real32) function var_r32(x)
        real(real32), intent(in) :: x(:)
        var_r32 = 0.0_real32
        if (size(x) > 1) var_r32 = sum((x - mean_r32(x))**2) / real(size(x) - 1, real32)
    end function var_r32

    pure real(real64) function var_r64(x)
        real(real64), intent(in) :: x(:)
        var_r64 = 0.0_real64
        if (size(x) > 1) var_r64 = sum((x - mean_r64(x))**2) / real(size(x) - 1, real64)
    end function var_r64

    pure real(real64) function var_int(x)
        integer, intent(in) :: x(:)
        var_int = var_r64(real(x, real64))
    end function var_int
end module stats
```

```fortran tests
program test_stats
    use stats
    use check_mod
    implicit none
    real(real32) :: m32
    m32 = mean([1.0_real32, 2.0_real32, 6.0_real32])
    call check_close('mean, real32', m32, 3.0_real32, 1.0e-6_real32)
    call check_eq('mean of real32 is real32', kind(mean([1.0_real32])), real32)
    call check_close('mean, real64', mean([0.5_real64, 1.5_real64]), 1.0_real64, 1.0e-15_real64)
    call check_close('mean, integers', mean([1, 2, 3, 4]), 2.5_real64, 1.0e-15_real64)
    call check_close('variance, integers 2,4,4,4,5,5,7,9', variance([2, 4, 4, 4, 5, 5, 7, 9]), &
                     32.0_real64 / 7.0_real64, 1.0e-12_real64)
    call check_close('variance, real32', variance([1.0_real32, 3.0_real32]), 2.0_real32, 1.0e-6_real32)
    call check_close('variance of one value is 0', variance([4.2_real64]), 0.0_real64, 0.0_real64)
    call check_done()
end program test_stats
```

**Line by line.** Three specifics per generic name, distinguished by type and kind. The real versions keep the caller's precision, so the result kind matches the input kind (the test checks `kind(mean(…))`). The integer versions convert once with `real(x, real64)` and reuse the real64 code, which avoids integer division and integer overflow in the sums. The two-pass variance subtracts the mean before squaring, avoiding the catastrophic cancellation of Σx² − n x̄² (Module 14). With fypp, the two real specifics would be one template.
:::

:::exercise Count elements of any rank
Write a subroutine `count_nonzero(x, n)` in a module `counting` that takes an assumed-rank `real(real64), intent(in) :: x(..)` and returns in `n` the number of elements that are not zero. Support ranks 0, 1, 2 and 3 with `select rank`, and set `n = -1` for any other rank.

```fortran starter
module counting
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
contains
    subroutine count_nonzero(x, n)
        real(real64), intent(in) :: x(..)
        integer, intent(out) :: n
        n = rank(x)
    end subroutine count_nonzero
end module counting
```

```fortran solution
module counting
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
contains
    subroutine count_nonzero(x, n)
        real(real64), intent(in) :: x(..)
        integer, intent(out) :: n
        select rank (x)
        rank (0)
            n = merge(1, 0, abs(x) > 0.0_real64)
        rank (1)
            n = count(abs(x) > 0.0_real64)
        rank (2)
            n = count(abs(x) > 0.0_real64)
        rank (3)
            n = count(abs(x) > 0.0_real64)
        rank default
            n = -1
        end select
    end subroutine count_nonzero
end module counting
```

```fortran tests
program test_counting
    use counting
    use check_mod
    implicit none
    real(real64) :: s, v(5), m(3, 4), t(2, 2, 2), q(1, 1, 1, 1)
    integer :: n
    s = 3.0_real64
    v = [0.0_real64, 1.0_real64, 0.0_real64, -2.0_real64, 0.5_real64]
    m = 0.0_real64
    m(2, :) = 1.0_real64
    t = 7.0_real64
    q = 1.0_real64
    call count_nonzero(s, n)
    call check_eq('scalar', n, 1)
    call count_nonzero(v, n)
    call check_eq('vector', n, 3)
    call count_nonzero(m, n)
    call check_eq('matrix', n, 4)
    call count_nonzero(t, n)
    call check_eq('rank 3', n, 8)
    call count_nonzero(q, n)
    call check_eq('rank 4 is unsupported', n, -1)
    call check_done()
end program test_counting
```

**Line by line.** Inside each `rank (k)` block, `x` behaves as an ordinary rank-k array, so whole-array intrinsics like `count` work. The bodies are textually identical for ranks 1 to 3; that's the price of `select rank` (a preprocessor loop would generate them). Comparing `abs(x) > 0` rather than `x /= 0` avoids gfortran's `-Wcompare-reals` warning and treats −0.0 as zero.
:::

## Challenge questions

**1.** Why can't a generic interface contain two functions that differ only in their result type, for example `parse(text)` returning an integer and `parse(text)` returning a real?

:::answer Answer
Generic resolution looks only at the actual arguments of the call, not at how the result is used, so `parse('3')` would match both and the compiler can't choose. (Expressions in Fortran are typed bottom-up; the context doesn't influence them.) Solutions: different names (`parse_int`, `parse_real`); a subroutine with an `intent(out)` argument whose type selects the specific (`call parse(text, value)`); or a `mold` argument (`parse(text, mold=0.0_dp)`), as the intrinsic `transfer` does.
:::

**2.** A library supports `real32`, `real64` and `real128`, and `complex` of each, for 40 routines. How many specifics are needed, and what's the practical way to maintain them?

:::answer Answer
Six type/kind combinations × 40 routines = 240 specific procedures, plus 40 generic interfaces. Writing them by hand would make every bug fix a 6-way edit. In practice, each routine is written once as a template (fypp or cpp with `#include`) and the specifics are generated at build time; stdlib and many other libraries do exactly this. Some codes avoid the problem by supporting one precision chosen at compile time through a single `wp` parameter.
:::

**3.** When is `class(*)` the right tool, and when is a generic interface better?

:::answer Answer
A generic interface resolves at compile time with full type checking and no run-time cost, and each specific is ordinary, optimisable code: use it when the types are known where the call is written (numerical kernels, utilities). `class(*)` defers the type to run time: use it when values of different types must live in the same container or flow through the same interface (heterogeneous lists, configuration values, message passing between components), accepting the `select type` and the loss of compile-time checking. A good pattern combines them: a generic front end (`set(key, 3)`, `set(key, 'x')`) storing into `class(*)` internally, as in the project.
:::

## Module project: a string-keyed hash table

**Goal.** Write a dictionary `dict_t` mapping string keys to values that may be integers, reals or strings, using **open addressing with linear probing** and automatic resizing when the table is 70% full. Provide:

- a generic `set(key, value)` with specifics for `integer`, `real(dp)` and `character(*)`, storing the value as `class(*)`;
- `get_int`, `get_real` and `get_str` with a `found` flag (and a type check);
- `has(key)`, `remove(key)` (with **tombstones**, so probing still works after deletions) and `size()`;
- a test driver that inserts many entries, forces several resizes, and verifies every value.

:::answer Full solution with line-by-line explanation
```fortran
module dictionary
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    implicit none
    private
    public :: dp, dict_t

    integer, parameter :: empty = 0, used = 1, deleted = 2

    type :: slot_t
        integer :: state = empty
        character(len=:), allocatable :: key
        class(*), allocatable :: value
    end type slot_t

    type :: dict_t
        private
        type(slot_t), allocatable :: slots(:)
        integer :: n_used = 0, n_deleted = 0
    contains
        procedure, private :: set_int, set_real, set_str
        generic :: set => set_int, set_real, set_str
        procedure :: get_int, get_real, get_str, has, remove, size => dict_size, capacity
        procedure, private :: find_slot, insert_value, grow
    end type dict_t

contains

    !> FNV-1a hash of a string, reduced to a table index in 1..n.
    pure integer function hash_index(key, n)
        character(len=*), intent(in) :: key
        integer, intent(in) :: n
        integer(int64) :: h
        integer :: i
        h = 2166136261_int64
        do i = 1, len(key)
            h = ieor(h, int(iachar(key(i:i)), int64))
            h = iand(h * 16777619_int64, 4294967295_int64)       ! keep 32 bits: no overflow in int64
        end do
        hash_index = int(modulo(h, int(n, int64))) + 1
    end function hash_index

    !> Position of key, or (if absent) the slot where it should be inserted; found tells which.
    subroutine find_slot(self, key, pos, found)
        class(dict_t), intent(in) :: self
        character(len=*), intent(in) :: key
        integer, intent(out) :: pos
        logical, intent(out) :: found
        integer :: i, first_free, n
        n = size(self%slots)
        found = .false.
        first_free = 0
        pos = hash_index(key, n)
        do i = 1, n                                     ! at most one full sweep
            select case (self%slots(pos)%state)
            case (empty)
                if (first_free == 0) first_free = pos
                exit                                    ! key can't be further along
            case (deleted)
                if (first_free == 0) first_free = pos   ! reusable, but keep probing for the key
            case (used)
                if (self%slots(pos)%key == key .and. len(self%slots(pos)%key) == len(key)) then
                    found = .true.
                    return
                end if
            end select
            pos = modulo(pos, n) + 1                    ! linear probing with wrap-around
        end do
        pos = first_free
    end subroutine find_slot

    recursive subroutine insert_value(self, key, value)
        class(dict_t), intent(inout) :: self
        character(len=*), intent(in) :: key
        class(*), intent(in) :: value
        integer :: pos
        logical :: found
        if (.not. allocated(self%slots)) allocate (self%slots(8))
        if (10 * (self%n_used + self%n_deleted + 1) > 7 * size(self%slots)) call self%grow()
        call self%find_slot(key, pos, found)
        if (.not. found) then
            if (self%slots(pos)%state == deleted) self%n_deleted = self%n_deleted - 1
            self%slots(pos)%state = used
            self%slots(pos)%key = key
            self%n_used = self%n_used + 1
        end if
        if (allocated(self%slots(pos)%value)) deallocate (self%slots(pos)%value)
        call store(value, self%slots(pos)%value)
    end subroutine insert_value

    subroutine store(value, slot_value)                 ! a helper keeps class(*) copies simple
        class(*), intent(in) :: value
        class(*), allocatable, intent(out) :: slot_value
        allocate (slot_value, source=value)
    end subroutine store

    !> Double the capacity and re-insert every live entry (this also discards tombstones).
    recursive subroutine grow(self)
        class(dict_t), intent(inout) :: self
        type(slot_t), allocatable :: old(:)
        integer :: i
        allocate (old(0))                               ! (silences a spurious gfortran warning)
        call move_alloc(self%slots, old)
        allocate (self%slots(2 * size(old)))
        self%n_used = 0
        self%n_deleted = 0
        do i = 1, size(old)
            if (old(i)%state == used) call self%insert_value(old(i)%key, old(i)%value)
        end do
    end subroutine grow

    subroutine set_int(self, key, value)
        class(dict_t), intent(inout) :: self
        character(len=*), intent(in) :: key
        integer, intent(in) :: value
        call self%insert_value(key, value)
    end subroutine set_int

    subroutine set_real(self, key, value)
        class(dict_t), intent(inout) :: self
        character(len=*), intent(in) :: key
        real(dp), intent(in) :: value
        call self%insert_value(key, value)
    end subroutine set_real

    subroutine set_str(self, key, value)
        class(dict_t), intent(inout) :: self
        character(len=*), intent(in) :: key, value
        call self%insert_value(key, value)
    end subroutine set_str

    integer function get_int(self, key, found) result(v)
        class(dict_t), intent(in) :: self
        character(len=*), intent(in) :: key
        logical, intent(out) :: found
        integer :: pos
        v = 0
        if (.not. allocated(self%slots)) then
            found = .false.
            return
        end if
        call self%find_slot(key, pos, found)
        if (.not. found) return
        select type (x => self%slots(pos)%value)
        type is (integer)
            v = x
        class default
            found = .false.                             ! present, but not an integer
        end select
    end function get_int

    real(dp) function get_real(self, key, found) result(v)
        class(dict_t), intent(in) :: self
        character(len=*), intent(in) :: key
        logical, intent(out) :: found
        integer :: pos
        v = 0.0_dp
        if (.not. allocated(self%slots)) then
            found = .false.
            return
        end if
        call self%find_slot(key, pos, found)
        if (.not. found) return
        select type (x => self%slots(pos)%value)
        type is (real(dp))
            v = x
        type is (integer)
            v = real(x, dp)                             ! integers are acceptable as reals
        class default
            found = .false.
        end select
    end function get_real

    function get_str(self, key, found) result(v)
        class(dict_t), intent(in) :: self
        character(len=*), intent(in) :: key
        logical, intent(out) :: found
        character(len=:), allocatable :: v
        integer :: pos
        v = ''
        if (.not. allocated(self%slots)) then
            found = .false.
            return
        end if
        call self%find_slot(key, pos, found)
        if (.not. found) return
        select type (x => self%slots(pos)%value)
        type is (character(len=*))
            v = x
        class default
            found = .false.
        end select
    end function get_str

    logical function has(self, key)
        class(dict_t), intent(in) :: self
        character(len=*), intent(in) :: key
        integer :: pos
        has = .false.
        if (allocated(self%slots)) call self%find_slot(key, pos, has)
    end function has

    subroutine remove(self, key)
        class(dict_t), intent(inout) :: self
        character(len=*), intent(in) :: key
        integer :: pos
        logical :: found
        if (.not. allocated(self%slots)) return
        call self%find_slot(key, pos, found)
        if (.not. found) return
        self%slots(pos)%state = deleted                 ! a tombstone: probing continues past it
        deallocate (self%slots(pos)%key, self%slots(pos)%value)
        self%n_used = self%n_used - 1
        self%n_deleted = self%n_deleted + 1
    end subroutine remove

    integer function dict_size(self)
        class(dict_t), intent(in) :: self
        dict_size = self%n_used
    end function dict_size

    integer function capacity(self)
        class(dict_t), intent(in) :: self
        capacity = 0
        if (allocated(self%slots)) capacity = size(self%slots)
    end function capacity

end module dictionary

program hash_table_demo
    use dictionary
    implicit none
    type(dict_t) :: d
    character(len=16) :: key
    integer :: i, errors, v
    logical :: found
    real(dp) :: x

    call d%set('n_atoms', 864)
    call d%set('temperature', 1.2_dp)
    call d%set('output', 'traj.xyz')
    call d%set('n_atoms', 1000)                         ! overwrite
    print '(a, i0)', 'n_atoms     = ', d%get_int('n_atoms', found)
    print '(a, f0.2)', 'temperature = ', d%get_real('temperature', found)
    print '(2a)', 'output      = ', d%get_str('output', found)
    x = d%get_real('output', found)
    print '(a, l1)', 'output as a real found? ', found

    errors = 0                                          ! stress test: 5000 keys, many resizes
    do i = 1, 5000
        write (key, '(a, i0)') 'key_', i
        call d%set(trim(key), i * i)
    end do
    do i = 1, 5000, 2                                   ! delete the odd keys
        write (key, '(a, i0)') 'key_', i
        call d%remove(trim(key))
    end do
    do i = 1, 5000
        write (key, '(a, i0)') 'key_', i
        v = d%get_int(trim(key), found)
        if (mod(i, 2) == 1 .and. found) errors = errors + 1
        if (mod(i, 2) == 0 .and. (.not. found .or. v /= i * i)) errors = errors + 1
    end do
    print '(/, a, i0, a, i0, a, i0)', 'entries: ', d%size(), ', capacity: ', d%capacity(), &
          ', errors: ', errors
    print '(a, l1, a, l1)', 'has key_42: ', d%has('key_42'), ', has key_43: ', d%has('key_43')
end program hash_table_demo
```

**Hashing.** FNV-1a mixes each character into a running hash with an XOR and a multiplication by a prime. Fortran has no unsigned integers, so the hash is kept to 32 bits inside a 64-bit integer with `iand`, which keeps every product below 2⁶³ and avoids overflow. `modulo` (not `mod`) maps it into 1..n.

**Open addressing.** Every entry lives directly in the `slots` array. To find a key, start at its hash position and step forward (wrapping around) until you find the key or an **empty** slot. Deleted entries become **tombstones**, not empty slots: otherwise a later key that had probed past the deleted one would become unreachable. `find_slot` remembers the first reusable slot (empty or tombstone) so inserts can fill tombstones.

**Load factor and resizing.** Linear probing slows sharply as the table fills, so `insert_value` doubles the capacity once used + deleted slots would exceed 70%. `grow` moves the old array out with `move_alloc` and re-inserts the live entries, which also discards all tombstones. Because `insert_value` calls `grow`, which calls `insert_value`, both must be declared `recursive`: without it, gfortran's `-fcheck=all` stops the program with "Recursive call to nonrecursive procedure". (Fortran 2018 made procedures recursive by default, but compilers still follow the older rule unless told otherwise, so mark recursion explicitly.)

**Generic front end, polymorphic storage.** `set` is a generic type-bound name with three specifics, so calls are checked at compile time, but all three store into a `class(*)` component via one routine. The typed getters use `select type` and report a type mismatch through `found` (with one deliberate conversion: an integer value is accepted by `get_real`). The `store` helper isolates the `allocate (…, source=…)` of a `class(*)` value, the same defensive pattern as in Module 10.

**Extensions.** Add `keys()` returning all keys as an array of a string type; support real arrays as values; replace linear probing with Robin Hood hashing and measure average probe lengths; compare speed with the binary tree of Module 11 on 10⁶ keys.
:::
