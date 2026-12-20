---
title: "Arrays II: Allocatable Arrays, Array Arguments and Performance"
part: Part II · Modern Fortran
focus: ★★★ Core
time: 10 h
summary: Allocatable arrays, allocate with stat and errmsg, automatic deallocation and reallocation on assignment; growing arrays with move_alloc; passing arrays to procedures as assumed-shape dummies (and why explicit-shape and assumed-size dummies belong to legacy code); automatic arrays and their stack-size risk; allocatable dummies and results and what intent(out) does to them; contiguity, array temporaries and copy-in/copy-out; do concurrent; the contiguous attribute; practical performance rules for array code. Project: a measurement analyser that reads an unknown amount of data, grows its storage, filters outliers, smooths and histograms the data.
---

Real data rarely has a size known when you write the program: the number of atoms comes from an input file, the grid size from a command-line option, the number of measurements from a sensor log. Module 5's arrays had fixed sizes. This module adds **allocatable arrays**, whose size is set at run time and which Fortran frees for you automatically, and shows how to pass arrays of any size to procedures safely and efficiently.

## 6.1 Allocatable arrays

```fortran
program allocatable_demo
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), allocatable :: x(:), grid(:, :)      ! the rank is fixed; the extents are not
    integer :: n, i, ierr
    character(len=200) :: msg

    n = 8
    allocate (x(n))                                ! now x has 8 elements
    x = [(real(i, dp)**2, i = 1, n)]
    print '(a, i0, a, l1)', 'size(x) = ', size(x), ', allocated: ', allocated(x)

    allocate (grid(0:n, -2:2), stat=ierr, errmsg=msg)   ! any bounds; check for failure
    if (ierr /= 0) error stop trim(msg)
    grid = 0.0_dp
    print '(a, 2i3, a, 2i3)', 'grid lbound', lbound(grid), ', ubound', ubound(grid)

    deallocate (x)                                 ! free it (optional: see below)
    print '(a, l1)', 'after deallocate, allocated(x) = ', allocated(x)

    x = [1.0_dp, 2.0_dp, 3.0_dp]                   ! assignment to an unallocated array allocates it
    print '(a, i0)', 'after assignment, size(x) = ', size(x)
    x = [x, 4.0_dp, 5.0_dp]                        ! and reallocates when the shape changes
    print '(a, 5f5.1)', 'appended: ', x
end program allocatable_demo
```

Key facts:

- Declare `allocatable` with deferred extents `(:)`, `(:, :)`, …; `allocate` gives the size and bounds.
- `allocated(x)` tells whether it currently has storage. Using an unallocated array is an error, caught by `-fcheck=all`.
- Allocating an array that's already allocated is an error; deallocate it first, or use assignment.
- **Reallocation on assignment** (Fortran 2003): assigning an array of a different shape to an allocatable variable reallocates it to match. This makes `x = [x, new]` an easy (but O(n) per call) way to append.
- **Automatic deallocation**: a local allocatable array is freed when the procedure returns. There's no `free` to forget, and no memory leak, unlike pointers in C or Fortran's own `pointer` arrays (Module 11).
- With `stat=`, a failed `allocate` (out of memory) returns a non-zero code instead of stopping the program, and `errmsg=` gets a description.

:::mem Allocatable arrays live on the heap; the variable holds a descriptor
```fortran
real(dp), allocatable :: x(:), tmp(:)
allocate (x(3)); x = [1, 2, 3]
allocate (tmp(6)); tmp(1:3) = x
call move_alloc(tmp, x)
```
@ 1 | Declared but not allocated: no storage yet
stack main
  x : real(dp)(:) -> NULL *
  tmp : real(dp)(:) -> NULL *
@ 2 | allocate(x(3)) creates 3 elements on the heap
stack main
  x : real(dp)(:) -> #a1 *
  tmp : real(dp)(:) -> NULL
heap
  #a1 : real(dp)(3) = 1 | 2 | 3 *
@ 3 | A bigger array, with the old values copied in
stack main
  x : real(dp)(:) -> #a1
  tmp : real(dp)(:) -> #a2 *
heap
  #a1 : real(dp)(3) = 1 | 2 | 3
  #a2 : real(dp)(6) = 1 | 2 | 3 | ? | ? | ? *
@ 4 | move_alloc: x's old storage is freed, x takes over tmp's storage, tmp becomes unallocated. Nothing is copied.
stack main
  x : real(dp)(:) -> #a2 *
  tmp : real(dp)(:) -> NULL *
heap
  #a1 (freed) : real(dp)(3) = 1 | 2 | 3
  #a2 : real(dp)(6) = 1 | 2 | 3 | ? | ? | ?
:::

## 6.2 Growing an array efficiently

`x = [x, value]` copies the whole array on every append: appending n items costs O(n²). For many appends, grow the **capacity** geometrically (double it) and track the number of used elements separately. `move_alloc(from, to)` transfers storage from one allocatable to another without copying:

```fortran
module growable
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine push(buffer, n, value)
        real(dp), allocatable, intent(inout) :: buffer(:)
        integer, intent(inout) :: n                ! number of elements in use
        real(dp), intent(in) :: value
        real(dp), allocatable :: tmp(:)
        if (.not. allocated(buffer)) allocate (buffer(4))
        if (n == size(buffer)) then                 ! full: double the capacity
            allocate (tmp(2 * size(buffer)))
            tmp(1:n) = buffer(1:n)
            call move_alloc(tmp, buffer)            ! buffer now owns the bigger storage
        end if
        n = n + 1
        buffer(n) = value
    end subroutine push
end module growable

program grow_demo
    use growable
    implicit none
    real(dp), allocatable :: data(:)
    integer :: n, i, capacity_changes, last_capacity
    n = 0
    capacity_changes = 0
    last_capacity = 0
    do i = 1, 1000000
        call push(data, n, sqrt(real(i, dp)))
        if (size(data) /= last_capacity) then
            capacity_changes = capacity_changes + 1
            last_capacity = size(data)
        end if
    end do
    print '(a, i0, a, i0, a, i0, a)', 'stored ', n, ' values in a buffer of ', size(data), &
          ' after ', capacity_changes, ' allocations'
    print '(a, f0.4)', 'mean = ', sum(data(1:n)) / n
end program grow_demo
```

A million appends need only 19 allocations, and each element is copied about twice on average: amortised O(1) per append, the same strategy as C++'s `std::vector` and Python's `list`.

:::exercise A set of unique integers
In a module `int_set`, write `subroutine add_unique(set, value)` where `set` is an `integer, allocatable, intent(inout) :: set(:)`. If `set` is not allocated, it becomes `[value]`; if `value` is already in `set`, nothing changes; otherwise `value` is appended. Also write a pure function `union(a, b)` returning an allocatable array with the elements of `a` followed by those of `b` that are not already present (keep first-appearance order; assume `a` has no duplicates).

```fortran starter
module int_set
    implicit none
contains
    subroutine add_unique(set, value)
        integer, allocatable, intent(inout) :: set(:)
        integer, intent(in) :: value
        set = [value]
    end subroutine add_unique

    pure function union(a, b) result(u)
        integer, intent(in) :: a(:), b(:)
        integer, allocatable :: u(:)
        u = [a, b]
    end function union
end module int_set
```

```fortran solution
module int_set
    implicit none
contains
    subroutine add_unique(set, value)
        integer, allocatable, intent(inout) :: set(:)
        integer, intent(in) :: value
        if (.not. allocated(set)) then
            set = [value]
        else if (.not. any(set == value)) then
            set = [set, value]
        end if
    end subroutine add_unique

    pure function union(a, b) result(u)
        integer, intent(in) :: a(:), b(:)
        integer, allocatable :: u(:)
        integer :: i
        u = a
        do i = 1, size(b)
            if (.not. any(u == b(i))) u = [u, b(i)]
        end do
    end function union
end module int_set
```

```fortran tests
program test_int_set
    use int_set
    use check_mod
    implicit none
    integer, allocatable :: s(:)
    call add_unique(s, 5)
    call check_eq('first add allocates', s, [5])
    call add_unique(s, 3)
    call add_unique(s, 5)
    call add_unique(s, 9)
    call check_eq('duplicates ignored, order kept', s, [5, 3, 9])
    call check_eq('union keeps first appearance', union([1, 2, 3], [3, 4, 1, 5, 4]), [1, 2, 3, 4, 5])
    call check_eq('union with empty', union([integer ::], [7, 7, 8]), [7, 8])
    call check_done()
end program test_int_set
```

**Line by line.** An allocatable dummy with `intent(inout)` lets the subroutine inspect, allocate and grow the caller's array. `.not. allocated(set)` must be tested first: `any(set == value)` on an unallocated array is an error. Because the `if … else if` evaluates the second condition only when the first is false, there is no short-circuit problem here. `set = [set, value]` relies on reallocation on assignment; it copies the array, which is fine for small sets (use a hash table, Module 17, for large ones). In `union`, starting from `u = a` and checking `any(u == b(i))` against the growing result also removes duplicates *within* `b`.
:::

## 6.3 Passing arrays to procedures

Declare array dummy arguments as **assumed-shape**, `x(:)`, `a(:, :)`: the procedure receives the array's shape along with the data, so `size`, `shape`, `lbound` and whole-array operations all work:

```fortran
module linalg_basics
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function norm2_of_rows(a) result(norms)
        real(dp), intent(in) :: a(:, :)                 ! assumed shape: any m x n matrix
        real(dp) :: norms(size(a, 1))                   ! automatic result sized from the argument
        integer :: i
        do i = 1, size(a, 1)
            norms(i) = norm2(a(i, :))                   ! norm2: Euclidean norm intrinsic (F2008)
        end do
    end function norm2_of_rows

    subroutine normalise_columns(a)
        real(dp), intent(inout) :: a(:, :)
        integer :: j
        do j = 1, size(a, 2)
            a(:, j) = a(:, j) / norm2(a(:, j))
        end do
    end subroutine normalise_columns

    subroutine show_bounds(v)
        real(dp), intent(in) :: v(:)
        print '(a, i0, a, i0)', '  inside the procedure: lbound ', lbound(v, 1), ', ubound ', ubound(v, 1)
    end subroutine show_bounds
end module linalg_basics

program pass_arrays
    use linalg_basics
    implicit none
    real(dp) :: m(2, 3), shifted(0:4)
    m = reshape([3.0_dp, 0.0_dp, 4.0_dp, 1.0_dp, 0.0_dp, 2.0_dp], [2, 3])
    print '(a, 2f8.4)', 'row norms: ', norm2_of_rows(m)
    call normalise_columns(m)
    print '(a, 6f8.4)', 'normalised columns (memory order): ', m
    print '(a, 3f8.4)', 'row norms of a section m(:, 2:3): ', norm2_of_rows(m(:, 2:3))
    shifted = 1.0_dp
    print '(a)', 'an array declared (0:4) passed as assumed shape:'
    call show_bounds(shifted)
end program pass_arrays
```

Note the last line: an assumed-shape dummy **starts at index 1** inside the procedure, whatever the actual argument's bounds. (Declare the dummy `v(0:)` to keep a lower bound of 0.)

**Legacy forms** you will meet in old code:

- **explicit shape**: `subroutine s(n, x)` with `real :: x(n)`: the size is passed separately and trusted. Still common, and needed for C interoperability and when the dummy should be a different shape from the actual (e.g. treating a 2-D array as 1-D).
- **assumed size**: `real :: x(*)`: the procedure doesn't know the size at all; whole-array operations and bounds checking are impossible. Avoid in new code.

Assumed-shape dummies require an explicit interface, yet another reason to put procedures in modules.

:::quiz single
Inside `subroutine s(v)` with `real, intent(in) :: v(:)`, called as `call s(w(10:20))`, what are `lbound(v,1)` and `ubound(v,1)`?
- [ ] 10 and 20
- [x] 1 and 11
- [ ] 0 and 10
- [ ] They're unknown inside the procedure
> An assumed-shape dummy has lower bound 1 by default (or the lower bound you declare, like `v(0:)`), and its extent comes from the actual argument: 11 elements.
:::

## 6.4 Automatic arrays and allocatable arguments

An **automatic array** is a local array whose size depends on arguments: `real(dp) :: work(size(x))`. It's created on entry and destroyed on return, which is convenient but, with most compilers, places it on the **stack**, which is typically limited to 8 MB. A large automatic array then crashes the program with a segmentation fault. Use a local `allocatable` for anything large (it goes on the heap and is still freed automatically), or raise the limit (`ulimit -s unlimited`; gfortran's `-fstack-arrays` moves even more onto the stack, `-fmax-stack-var-size` controls it).

**Allocatable dummy arguments** let a procedure allocate, resize or deallocate the caller's array. With `intent(out)`, the actual argument is **deallocated on entry**:

```fortran
module readers
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine make_table(n, table)
        integer, intent(in) :: n
        real(dp), allocatable, intent(out) :: table(:, :)    ! deallocated on entry, then allocated here
        integer :: i
        allocate (table(n, 2))
        table(:, 1) = [(real(i, dp), i = 1, n)]
        table(:, 2) = table(:, 1)**2
    end subroutine make_table

    function evens(k) result(e)                              ! an allocatable function result
        integer, intent(in) :: k
        integer, allocatable :: e(:)
        integer :: i
        e = [(2 * i, i = 1, k)]
    end function evens
end module readers

program allocatable_args
    use readers
    implicit none
    real(dp), allocatable :: t(:, :)
    integer, allocatable :: e(:)
    call make_table(3, t)
    print '(a, 2i3)', 'shape after make_table(3): ', shape(t)
    call make_table(5, t)                    ! fine: intent(out) deallocated the old 3x2 table
    print '(a, 2i3)', 'shape after make_table(5): ', shape(t)
    e = evens(6)
    print '(a, 6i3)', 'evens(6) = ', e
end program allocatable_args
```

## 6.5 Contiguity, temporaries and copy-in/copy-out

An array section with a stride, such as `a(1, :)` (a row of a column-major matrix) or `v(::2)`, is **not contiguous** in memory. When such a section is passed to a procedure that needs contiguous data (an explicit-shape or assumed-size dummy, or a C function), the compiler creates a **temporary copy**: it copies the elements in, calls the procedure, and copies them back out. This is correct, but for large arrays in hot loops it can cost more than the computation. gfortran reports where it does this:

```fortran warn temps
module work
    implicit none
contains
    subroutine scale_old_style(n, x)          ! explicit-shape dummy: must be contiguous
        integer, intent(in) :: n
        real, intent(inout) :: x(n)
        x = 2.0 * x
    end subroutine scale_old_style
end module work

program temporaries
    use work
    implicit none
    real :: a(4, 3)
    a = 1.0
    call scale_old_style(3, a(2, :))          ! row 2: stride 4 in memory -> copy-in/copy-out
    print '(4f5.1)', a
end program temporaries
```

This example is compiled with the extra flag `-Warray-temporaries`, which makes gfortran print "Creating array temporary" wherever it copies; add the flag yourself when tuning performance. Because the course also compiles with `-fcheck=all`, the program additionally prints a run-time warning each time the temporary is actually created. Assumed-shape dummies (`x(:)`) accept strided sections without copying. The `contiguous` attribute on an assumed-shape dummy promises contiguous data, which lets the compiler vectorise more easily, at the price of a copy when a caller passes a strided section.

:::quiz multi
Which of these actual arguments are contiguous in memory, for `real :: a(100, 100)`?
- [x] `a(:, 5)`
- [ ] `a(5, :)`
- [x] `a(:, 3:7)`
- [ ] `a(1:50, 3:7)`
- [x] `a`
> Whole columns are contiguous, so a set of complete adjacent columns is too. A row has a stride of 100, and a block of partial columns has gaps between the columns.
:::

## 6.6 do concurrent

`do concurrent` tells the compiler that the iterations are **independent**: they may run in any order, in parallel or vectorised. It's a promise you make, not something the compiler verifies in general:

```fortran
program concurrent_demo
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n = 400
    real(dp) :: u(0:n+1, 0:n+1), u_new(n, n), h
    integer :: i, j

    h = 1.0_dp / (n + 1)
    u = 0.0_dp
    u(0, :) = 1.0_dp                                    ! hot top boundary

    ! one Jacobi relaxation sweep for Laplace's equation: every point uses only OLD values
    do concurrent (j = 1:n, i = 1:n)
        u_new(i, j) = 0.25_dp * (u(i-1, j) + u(i+1, j) + u(i, j-1) + u(i, j+1))
    end do
    u(1:n, 1:n) = u_new
    print '(a, 3f8.4)', 'first interior row after one sweep (first 3 values): ', u(1, 1:3)
    print '(a, es10.3, a, f0.6)', 'h = ', h, ', sum of interior values = ', sum(u(1:n, 1:n))
end program concurrent_demo
```

Rules: no iteration may read a variable another iteration writes, no `exit`, and only `pure` procedures can be called inside. Fortran 2018 adds locality specifiers (`local(tmp)`, `shared(u)`, `default(none)`) and Fortran 2023 adds `reduce(+: s)`. With `-ftree-parallelize-loops=N` (gfortran) or `-stdpar=gpu` (NVIDIA nvfortran), `do concurrent` loops can run on several cores or on a GPU without any directives (Module 25).

:::exercise Standardise the columns of a data matrix
In a module `preprocess`, write `subroutine standardise(x, mean, std)` where `x(:, :)` is `intent(inout)` with one **sample per row** and one **variable per column**. It must return, in **allocatable** `intent(out)` arrays `mean(:)` and `std(:)` (one entry per column), the column means and sample standard deviations (divide by `n − 1`), and overwrite each column of `x` with `(x − mean)/std`. Columns with `std = 0` should just be centred (subtract the mean). Use whole-array/column operations.

```fortran starter
module preprocess
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine standardise(x, mean, std)
        real(dp), intent(inout) :: x(:, :)
        real(dp), allocatable, intent(out) :: mean(:), std(:)
        allocate (mean(size(x, 2)), std(size(x, 2)))
        mean = 0.0_dp
        std = 1.0_dp
    end subroutine standardise
end module preprocess
```

```fortran solution
module preprocess
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine standardise(x, mean, std)
        real(dp), intent(inout) :: x(:, :)
        real(dp), allocatable, intent(out) :: mean(:), std(:)
        integer :: n, j
        n = size(x, 1)
        mean = sum(x, dim=1) / n                       ! allocated on assignment
        allocate (std(size(x, 2)))
        do j = 1, size(x, 2)
            x(:, j) = x(:, j) - mean(j)
            std(j) = sqrt(sum(x(:, j)**2) / (n - 1))
            if (std(j) > 0.0_dp) x(:, j) = x(:, j) / std(j)
        end do
    end subroutine standardise
end module preprocess
```

```fortran tests
program test_preprocess
    use preprocess
    use check_mod
    implicit none
    real(dp) :: x(4, 3)
    real(dp), allocatable :: m(:), s(:)
    x(:, 1) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]
    x(:, 2) = [10.0_dp, 10.0_dp, 10.0_dp, 10.0_dp]          ! constant column
    x(:, 3) = [2.0_dp, 4.0_dp, 4.0_dp, 6.0_dp]
    call standardise(x, m, s)
    call check_close('means', m, [2.5_dp, 10.0_dp, 4.0_dp], 1.0e-12_dp)
    call check_close('std devs', s, [sqrt(5.0_dp / 3.0_dp), 0.0_dp, sqrt(8.0_dp / 3.0_dp)], 1.0e-12_dp)
    call check_close('column means are now 0', sum(x, dim=1), [0.0_dp, 0.0_dp, 0.0_dp], 1.0e-12_dp)
    call check_close('column 1 has unit sample variance', sum(x(:, 1)**2) / 3.0_dp, 1.0_dp, 1.0e-12_dp)
    call check_close('constant column centred, not divided', x(:, 2), [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], 1.0e-12_dp)
    call standardise(x, m, s)                                 ! second call: intent(out) frees old arrays
    call check_close('already standardised: mean 0', m(1), 0.0_dp, 1.0e-12_dp)
    call check_done()
end program test_preprocess
```

**Line by line.** `sum(x, dim=1)` gives all column sums at once; assigning to the unallocated `mean` allocates it with the right size. Each column `x(:, j)` is contiguous (column-major!), so these operations stream through memory. Centring first and then computing the standard deviation from the centred values is the numerically stable "two-pass" algorithm; the one-pass formula `Σx²/n − mean²` suffers cancellation when the mean is large compared with the spread. Because `mean` and `std` are `allocatable, intent(out)`, the second call starts with them deallocated, so re-allocating them is legal.
:::

## 6.7 Performance rules for array code

1. **Traverse in memory order**: first index innermost. Prefer whole-array operations and intrinsics, which do it for you.
2. **Avoid allocating in inner loops**: allocate work arrays once, outside the hot loop, and reuse them.
3. **Watch for hidden temporaries**: strided sections passed to explicit-shape dummies, overlapping array assignments the compiler can't prove safe, and array expressions in function arguments. Compile with `-Warray-temporaries` when tuning.
4. **Use `real(dp)` arrays, not arrays of derived types, in hot numerical loops** (structure of arrays rather than array of structures, Module 22).
5. **Let the compiler vectorise**: `-O2`/`-O3` with `-march=native`, simple loop bodies, `contiguous` data, no I/O or procedure calls with side effects inside the loop.
6. **Measure**: `system_clock` for wall time, profilers for detail (Module 22). Intuition about performance is wrong surprisingly often.

## Challenge questions

**1.** A subroutine declares `real(dp) :: work(n, n)` with `n` an argument. It works for `n = 500` but crashes with a segmentation fault for `n = 2000`. Why, and what's the fix?

:::answer Answer
`work` is an automatic array, usually placed on the stack; 2000² × 8 bytes = 32 MB exceeds the default stack limit (often 8 MB), so the program crashes on entry, before any of its code runs. Fix: `real(dp), allocatable :: work(:, :)` plus `allocate (work(n, n))`: heap storage, still freed automatically on return. (Raising the stack limit with `ulimit -s` also works, but it depends on the environment and on every thread's stack size in OpenMP.)
:::

**2.** Why is appending with `x = [x, v]` in a loop of 10⁶ iterations slow, and how does the doubling strategy fix it?

:::answer Answer
Each assignment allocates a new array one element longer and copies all existing elements: Σk ≈ n²/2 = 5×10¹¹ copies for n = 10⁶. Doubling the capacity when full means reallocations happen only at sizes 4, 8, 16, …, and the total copying is 4 + 8 + … + n < 2n: amortised O(1) per append. `move_alloc` makes each reallocation copy the data only once.
:::

**3.** What's the difference between an allocatable array and a pointer array (`real, pointer :: p(:)`) as far as memory leaks are concerned?

:::answer Answer
An allocatable array has a single owner: it's deallocated automatically when it goes out of scope, when it's reallocated by assignment, or when it's an `intent(out)` dummy; it can never leak or dangle. A pointer can be associated with storage that several pointers share, so Fortran can't know when the memory is no longer needed: you must `deallocate` it explicitly, forgetting leaks memory, and deallocating while another pointer still refers to it leaves that pointer dangling. Use allocatables for data; use pointers only when you need aliasing or linked structures (Module 11).
:::

## Module project: a measurement analyser

**Goal.** Write a program that reads an unknown number of measurements from standard input (one value per line, ending at end of file) into a growable allocatable array, and then:

- reports count, mean, standard deviation, median, minimum and maximum;
- removes outliers more than 3 standard deviations from the mean with `pack`;
- smooths the cleaned series with a centred moving average using sections;
- prints a text histogram with 10 bins.

:::answer Full solution with line-by-line explanation
```fortran
module analysis
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, read_series, mean_std, median, moving_average, histogram

contains

    subroutine read_series(values, n)
        real(dp), allocatable, intent(out) :: values(:)
        integer, intent(out) :: n
        real(dp), allocatable :: tmp(:)
        real(dp) :: v
        integer :: ios
        allocate (values(16))
        n = 0
        do
            read (*, *, iostat=ios) v
            if (ios /= 0) exit                      ! end of file (or unreadable line): stop
            if (n == size(values)) then
                allocate (tmp(2 * size(values)))
                tmp(1:n) = values(1:n)
                call move_alloc(tmp, values)
            end if
            n = n + 1
            values(n) = v
        end do
        values = values(1:n)                        ! trim the spare capacity (reallocates)
    end subroutine read_series

    pure subroutine mean_std(x, mean, std)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: mean, std
        mean = sum(x) / size(x)
        std = sqrt(sum((x - mean)**2) / max(1, size(x) - 1))
    end subroutine mean_std

    function median(x) result(med)
        real(dp), intent(in) :: x(:)
        real(dp) :: med
        real(dp) :: s(size(x)), key
        integer :: i, j, n
        n = size(x)
        s = x
        do i = 2, n                                  ! insertion sort: fine for modest n
            key = s(i)
            j = i - 1
            do while (j >= 1)
                if (s(j) <= key) exit
                s(j + 1) = s(j)
                j = j - 1
            end do
            s(j + 1) = key
        end do
        if (mod(n, 2) == 1) then
            med = s((n + 1) / 2)
        else
            med = 0.5_dp * (s(n / 2) + s(n / 2 + 1))
        end if
    end function median

    pure function moving_average(x, half_width) result(y)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: half_width
        real(dp) :: y(size(x))
        integer :: i, lo, hi, n
        n = size(x)
        do i = 1, n
            lo = max(1, i - half_width)
            hi = min(n, i + half_width)
            y(i) = sum(x(lo:hi)) / (hi - lo + 1)     ! a section: the window around i
        end do
    end function moving_average

    subroutine histogram(x, nbins)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: nbins
        integer :: counts(nbins), b, i
        real(dp) :: lo, width
        lo = minval(x)
        width = (maxval(x) - lo) / nbins
        counts = 0
        do i = 1, size(x)
            b = min(nbins, 1 + int((x(i) - lo) / width))
            counts(b) = counts(b) + 1
        end do
        do b = 1, nbins
            print '(f9.3, a, f9.3, a, i4, 1x, a)', lo + (b - 1) * width, ' to ', lo + b * width, ' |', counts(b), &
                  repeat('*', nint(50.0_dp * counts(b) / maxval(counts)))
        end do
    end subroutine histogram

end module analysis

program measurement_analyser
    use analysis
    implicit none
    real(dp), allocatable :: raw(:), clean(:), smooth(:)
    real(dp) :: mean, std
    integer :: n

    call read_series(raw, n)
    if (n < 3) error stop 'need at least 3 measurements'
    call mean_std(raw, mean, std)
    print '(a, i0)', 'measurements: ', n
    print '(a, f0.4, a, f6.4)', 'mean = ', mean, ', standard deviation = ', std
    print '(a, f0.4, a, f0.4, a, f0.4)', 'median = ', median(raw), ', min = ', minval(raw), ', max = ', maxval(raw)

    clean = pack(raw, abs(raw - mean) <= 3.0_dp * std)
    print '(/, a, i0, a)', 'removed ', n - size(clean), ' outlier(s) beyond 3 standard deviations'
    call mean_std(clean, mean, std)
    print '(a, f0.4, a, f6.4)', 'cleaned: mean = ', mean, ', standard deviation = ', std

    smooth = moving_average(clean, 2)
    print '(/, a)', 'first 8 values, cleaned and smoothed (window of 5):'
    print '(8f8.3)', clean(1:min(8, size(clean)))
    print '(8f8.3)', smooth(1:min(8, size(smooth)))

    print '(/, a)', 'histogram of the cleaned data:'
    call histogram(clean, 10)
end program measurement_analyser
```

```stdin
20.1
19.8
20.4
21.0
19.5
20.2
20.9
19.9
35.0
20.3
20.6
19.7
20.0
20.8
19.6
20.5
20.1
19.4
20.7
20.2
4.0
20.0
20.3
19.9
```

**Reading an unknown amount.** `read (*, *, iostat=ios) v` returns a non-zero `ios` at end of file instead of stopping the program, so the unbounded loop ends cleanly (Module 13 covers I/O status codes). Storage doubles when full, exactly as in section 6.2. The final `values = values(1:n)` uses reallocation on assignment to trim the unused capacity.

**Statistics.** `mean_std` is pure and uses the two-pass formula. `median` sorts a *local copy* (`s(size(x))` is an automatic array, fine for small data) with insertion sort; Module 17 covers better sorting algorithms. Note the inner loop: `exit` when `s(j) <= key` instead of a combined condition `j >= 1 .and. s(j) > key`, because Fortran doesn't short-circuit `.and.` and `s(0)` would be out of bounds.

**Outliers.** One `pack` with a whole-array mask keeps the values within 3σ. The two planted outliers (35.0 and 4.0) inflate the first standard deviation, which is why the robust **median** is a better summary of raw data than the mean.

**Smoothing.** Each output of the moving average is the `sum` of a section `x(lo:hi)`; clamping `lo` and `hi` handles the ends by averaging over the part of the window that exists.

**Histogram.** Values map to bins with `1 + int((x − lo)/width)`, clamped so that the maximum lands in the last bin. `repeat('*', k)` builds each bar, scaled to at most 50 characters.

**Extensions.** Replace the 3σ rule with the more robust median absolute deviation (MAD); allow the bin count and window width as command-line arguments (`get_command_argument`, Module 13); read two columns (time and value) and fit a straight line by least squares.
:::
