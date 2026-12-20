---
title: "Arrays I: Whole-Array Programming"
part: Part I · Foundations
focus: ★★★ Core
time: 10 h
summary: Declaring arrays of any rank with any bounds; rank, shape, size, lbound and ubound; column-major storage and why loop order matters; array constructors, implied do loops and reshape; whole-array expressions, conformance and scalar broadcasting; array sections with strides, and sections as views that can be assigned; where/elsewhere and logical masks; reduction intrinsics (sum, product, maxval, minloc, count, any, all) with dim and mask; matmul, dot_product, transpose; spread, pack, merge, cshift and eoshift. Project: Conway's Game of Life on a torus, written entirely with whole-array operations.
---

Arrays are why Fortran exists. Most languages treat an array as a container you loop over; Fortran treats it as a **mathematical object** you can add, multiply, slice, mask and reduce in single statements, with the compiler turning those statements into tight, vectorised loops. Code written this way is shorter, closer to the equations, and usually as fast as hand-written loops. This module covers fixed-size arrays and the whole-array toolkit; Module 6 adds dynamic (allocatable) arrays and passing arrays to procedures.

## 5.1 Declaring arrays

```fortran
program declare
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: temperature(24)           ! 24 elements, indices 1..24 (the default lower bound is 1)
    real(dp) :: offset(-5:5)              ! 11 elements, indices -5..5
    integer :: grid(3, 4)                 ! rank 2: 3 rows x 4 columns
    real(dp), dimension(10, 10, 10) :: field   ! rank 3, declared with the dimension attribute

    temperature = 15.0_dp                 ! a scalar assigned to every element
    offset = 0.0_dp
    grid = 0
    field = 1.0_dp

    print '(a, i0, a, i0)', 'rank(grid) = ', rank(grid), ', size(grid) = ', size(grid)
    print '(a, 2i3)', 'shape(grid) = ', shape(grid)
    print '(a, i0, a, i0)', 'offset bounds: ', lbound(offset, 1), ' to ', ubound(offset, 1)
    print '(a, i0, a, i0)', 'size(field) = ', size(field), ', extent along dim 2 = ', size(field, 2)
    print '(a, f6.1)', 'temperature(13) = ', temperature(13)
end program declare
```

Terminology:

- **rank**: the number of dimensions (up to 15);
- **extent**: the number of elements along one dimension;
- **shape**: the list of extents, `[3, 4]` for `grid`;
- **size**: the total number of elements;
- **bounds**: the lowest and highest index in each dimension (any integers, even negative; useful for grids centred on 0 or for ghost cells).

## 5.2 Column-major order

Memory is one-dimensional, so a 2-D array must be laid out in a line. Fortran stores arrays **column by column**: `a(1,1), a(2,1), a(3,1), a(1,2), …`. The **first index varies fastest**. (C and Python/NumPy, by default, do the opposite.)

This matters for speed. The CPU loads memory in cache lines of 64 bytes (8 doubles); touching neighbouring addresses one after another is fast, jumping around is slow. So **make the first index the innermost loop**. Step through both loop orders in the widget and watch the cache misses:

:::widget colmajor m=4 n=5
:::

```fortran
program loop_order
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    implicit none
    integer, parameter :: n = 2000
    real(dp), allocatable :: a(:, :)
    real(dp) :: s
    integer :: i, j
    integer(int64) :: t0, t1, rate

    allocate (a(n, n))
    a = 1.0_dp

    call system_clock(t0, rate)
    s = 0.0_dp
    do j = 1, n             ! columns outside
        do i = 1, n         ! rows inside: consecutive memory, fast
            s = s + a(i, j)
        end do
    end do
    call system_clock(t1)
    print '(a, f8.1, a, f0.0)', 'column-major order (i inner): ', 1000.0_dp * real(t1 - t0, dp) / real(rate, dp), ' ms, sum = ', s

    call system_clock(t0)
    s = 0.0_dp
    do i = 1, n             ! rows outside
        do j = 1, n         ! columns inside: stride of n elements, slow
            s = s + a(i, j)
        end do
    end do
    call system_clock(t1)
    print '(a, f8.1, a, f0.0)', 'row-major order (j inner):    ', 1000.0_dp * real(t1 - t0, dp) / real(rate, dp), ' ms, sum = ', s
end program loop_order
```

(`allocatable` arrays, used here so the 32 MB array isn't on the stack, are explained in Module 6; `system_clock` reads a timer.) Expect the wrong order to be several times slower; the gap grows with the array size and with optimisation. Whole-array operations such as `s = sum(a)` always use the right order automatically.

:::quiz single
For `real :: t(100, 50)`, which element is stored immediately after `t(100, 7)` in memory?
- [ ] `t(1, 7)`
- [x] `t(1, 8)`
- [ ] `t(100, 8)`
- [ ] `t(99, 7)`
> Column-major: within column 7 the first index runs 1..100; after `t(100,7)` comes the start of column 8, `t(1,8)`.
:::

## 5.3 Array constructors and reshape

```fortran
program constructors
    implicit none
    integer :: i, j
    integer :: squares(10), m(2, 3)
    real :: x(5)

    squares = [(i**2, i = 1, 10)]                ! implied do loop inside an array constructor
    x = [0.0, 0.25, 0.5, 0.75, 1.0]              ! square brackets (old code uses (/ ... /))
    m = reshape([1, 2, 3, 4, 5, 6], [2, 3])      ! filled column by column
    print '(10i4)', squares
    print '(5f6.2)', x
    do i = 1, 2
        print '(3i3)', (m(i, j), j = 1, 3)       ! print row i: an implied do in an I/O list
    end do
    print '(a, 6i3)', 'm in memory order: ', m
    print '(a, 6i3)', 'reshape with order=[2,1] (row by row): ', reshape([1, 2, 3, 4, 5, 6], [2, 3], order=[2, 1])
end program constructors
```

`reshape(source, shape)` pours the source elements into the new shape in column-major order. Printing a whole 2-D array with `print *, m` also uses memory order, so to show a matrix row by row, print one row at a time (or print `transpose(m)` with a format of `n` items per line).

## 5.4 Whole-array expressions

Arithmetic operators and elemental functions work **element by element** on arrays of the same shape (**conformable** arrays); a scalar is combined with every element:

```fortran
program whole_array
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n = 6
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: t(n), x(n), v(n), energy(n)
    integer :: i
    real(dp), parameter :: omega = 2.0_dp, mass = 0.5_dp

    t = [(real(i - 1, dp) * pi / (n - 1), i = 1, n)]   ! n times from 0 to pi
    x = cos(omega * t)                                 ! elemental intrinsic on a whole array
    v = -omega * sin(omega * t)
    energy = 0.5_dp * mass * v**2 + 0.5_dp * mass * omega**2 * x**2

    print '(a, 6f8.4)', 't      = ', t
    print '(a, 6f8.4)', 'x      = ', x
    print '(a, 6f8.4)', 'energy = ', energy        ! constant: energy is conserved
    print '(a, es9.2)', 'max deviation from mean energy: ', maxval(abs(energy - sum(energy) / n))
end program whole_array
```

Every line is one array statement with no loop in sight, and reads like the physics: `x = cos(ωt)`, `E = ½mv² + ½mω²x²`. Arrays in one expression must have the **same shape**: adding a 5-element array to a 6-element one is a compile-time error (or, for dynamic sizes, a run-time error caught by `-fcheck=bounds`).

One subtle rule: in an array assignment, the **entire right-hand side is evaluated before anything is stored**, as if into a temporary. So `a(2:n) = a(1:n-1)` correctly shifts the array, even though the sections overlap.

## 5.5 Array sections

A **section** `a(lo:hi:stride)` selects part of an array; it's itself an array and can be used anywhere an array can, including on the left of an assignment. Try sections in the widget:

:::widget slicer expr=b(2:5, 1:6:2)
:::

```fortran
program sections
    implicit none
    integer :: v(10), b(4, 5), i, j

    v = [(i, i = 1, 10)]
    print '(a, 10i3)', 'v          = ', v
    print '(a, 10i3)', 'v(3:7)     = ', v(3:7)
    print '(a, 10i3)', 'v(::2)     = ', v(::2)          ! odd elements
    print '(a, 10i3)', 'v(10:1:-3) = ', v(10:1:-3)      ! backwards with stride 3
    v(2:10:2) = 0                                        ! assign through a section: even elements become 0
    print '(a, 10i3)', 'after v(2:10:2) = 0: ', v

    b = reshape([(i, i = 1, 20)], [4, 5])
    print '(a, 5i3)', 'row 2:          ', b(2, :)         ! rank reduced to 1
    print '(a, 4i3)', 'column 3:       ', b(:, 3)
    print '(a, 4i3)', 'b(2:3, 4:5) =   ', b(2:3, 4:5)     ! a 2x2 block, printed in memory order
    b(:, 1) = b(:, 1) + 100                              ! modify a whole column
    do i = 1, 4
        print '(5i5)', (b(i, j), j = 1, 5)
    end do
end program sections
```

- Omitted bounds default to the array's bounds: `v(:5)`, `v(6:)`, `v(:)`.
- A single index in one dimension (`b(2, :)`) reduces the rank: the result is a rank-1 array.
- Sections are **views**, not copies: assigning to `v(2:10:2)` changes `v`.
- **Vector subscripts** select arbitrary elements: `v([1, 4, 9])`. Unlike sections, they may repeat elements, so a vector-subscripted section can't be assigned to if it repeats.

:::exercise Finite differences with sections
In a module `finite_diff`, write a pure function `gradient(f, h)` taking `real(dp), intent(in) :: f(:)` (samples of a function at spacing `h`) and returning an array of the same size with the derivative: central differences `(f(i+1) − f(i−1))/(2h)` in the interior, and one-sided second-order formulas at the ends: `(−3f(1) + 4f(2) − f(3))/(2h)` and `(3f(n) − 4f(n−1) + f(n−2))/(2h)`. Use **array sections, not loops**, for the interior. Assume `size(f) ≥ 3`.

```fortran starter
module finite_diff
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function gradient(f, h) result(df)
        real(dp), intent(in) :: f(:), h
        real(dp) :: df(size(f))
        df = f / h
    end function gradient
end module finite_diff
```

```fortran solution
module finite_diff
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function gradient(f, h) result(df)
        real(dp), intent(in) :: f(:), h
        real(dp) :: df(size(f))
        integer :: n
        n = size(f)
        df(2:n-1) = (f(3:n) - f(1:n-2)) / (2.0_dp * h)
        df(1) = (-3.0_dp * f(1) + 4.0_dp * f(2) - f(3)) / (2.0_dp * h)
        df(n) = (3.0_dp * f(n) - 4.0_dp * f(n-1) + f(n-2)) / (2.0_dp * h)
    end function gradient
end module finite_diff
```

```fortran tests
program test_finite_diff
    use finite_diff
    use check_mod
    implicit none
    integer, parameter :: n = 101
    real(dp) :: x(n), h, df(n)
    integer :: i
    h = 0.01_dp
    x = [(real(i - 1, dp) * h, i = 1, n)]

    df = gradient(x**2, h)                                  ! exact for quadratics
    call check_close('d/dx x^2 = 2x (whole array)', df, 2.0_dp * x, 1.0e-10_dp)
    call check_close('left end', df(1), 0.0_dp, 1.0e-10_dp)
    call check_close('right end', df(n), 2.0_dp, 1.0e-10_dp)
    df = gradient(sin(x), h)
    call check_close('d/dx sin = cos (second order)', df, cos(x), 1.0e-4_dp)
    call check_close('constant has zero derivative', gradient([5.0_dp, 5.0_dp, 5.0_dp], 0.1_dp), &
                     [0.0_dp, 0.0_dp, 0.0_dp], 1.0e-12_dp)
    call check_done()
end program test_finite_diff
```

**Line by line.** The result array is declared `df(size(f))`, an *automatic* result whose size depends on the argument. `f(3:n) − f(1:n−2)` lines up `f(i+1)` with `f(i−1)` for every interior `i` at once: element `k` of the first section is `f(k+2)`, of the second `f(k)`, and they're stored into `df(k+1)`. The one-sided formulas come from fitting a parabola through three points; like the central difference they are exact for quadratics, which is why the first test can demand 10⁻¹⁰. For `sin`, the error is O(h²) ≈ 10⁻⁵.
:::

## 5.6 Masks and where

Comparisons on arrays give **logical arrays** (masks). `where` assigns only where a mask is true:

```fortran
program masks
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: signal(8) = [0.5_dp, -1.2_dp, 3.4_dp, 0.0_dp, -0.1_dp, 2.2_dp, -3.3_dp, 1.0_dp]
    real(dp) :: log_mag(8)

    print '(a, 8l3)', 'signal > 0:  ', signal > 0.0_dp
    print '(a, i0)', 'count(> 0) = ', count(signal > 0.0_dp)
    print '(a, l1, a, l1)', 'any(< -3) = ', any(signal < -3.0_dp), ',  all(abs < 5) = ', all(abs(signal) < 5.0_dp)

    where (abs(signal) > 0.0_dp)
        log_mag = log10(abs(signal))           ! computed only where the mask is true
    elsewhere
        log_mag = -huge(1.0_dp)                ! a sentinel for zero
    end where
    print '(a, 8f7.2)', 'log10|signal| (where nonzero): ', merge(log_mag, 0.0_dp, log_mag > -1.0e300_dp)

    where (signal < 0.0_dp) signal = 0.0_dp     ! single-statement form: clip negative values
    print '(a, 8f6.2)', 'clipped: ', signal
end program masks
```

Inside `where`, an elemental function like `log10` is evaluated only for elements where the mask is true, so it never sees a zero. `merge(a, b, mask)` picks `a` where `mask` is true and `b` elsewhere, element by element (both `a` and `b` are evaluated).

## 5.7 Reductions and matrix intrinsics

```fortran
program reductions
    implicit none
    integer :: scores(3, 4), i
    real :: a(2, 3), b(3, 2), u(3), w(3)

    ! 3 students (rows) x 4 tests (columns)
    scores = reshape([70, 85, 92, 64, 90, 88, 75, 79, 95, 80, 72, 99], [3, 4])
    print '(a, i0)', 'sum of all scores: ', sum(scores)
    print '(a, 3i5)', 'total per student (sum over dim 2): ', sum(scores, dim=2)
    print '(a, 4i5)', 'best per test (maxval over dim 1):  ', maxval(scores, dim=1)
    print '(a, 2i3)', 'position of the overall minimum:    ', minloc(scores)
    print '(a, 3i5)', 'number of scores >= 80 per student: ', count(scores >= 80, dim=2)
    print '(a, f6.2)', 'mean of scores >= 80: ', real(sum(scores, mask=scores >= 80)) / count(scores >= 80)

    a = reshape([1.0, 4.0, 2.0, 5.0, 3.0, 6.0], [2, 3])     ! [[1 2 3],[4 5 6]]
    b = transpose(a)
    print '(a)', 'matmul(a, transpose(a)) ='
    do i = 1, 2
        print '(2f8.1)', matmul(a(i:i, :), b)                ! row i of the product
    end do
    u = [1.0, 2.0, 3.0]; w = [4.0, 5.0, 6.0]
    print '(a, f6.1)', 'dot_product(u, w) = ', dot_product(u, w)
    print '(a, 3f6.1)', 'product of elements: ', product(u), product(w), product([2.0, 0.5])
end program reductions
```

| Intrinsic | Returns |
|---|---|
| `sum`, `product` | sum / product of elements (optionally along `dim`, only where `mask`) |
| `maxval`, `minval` | largest / smallest element |
| `maxloc`, `minloc` | **index** (array of indices, one per dimension) of the largest / smallest |
| `count`, `any`, `all` | how many / whether any / whether all elements of a logical array are true |
| `matmul(a, b)` | matrix product (also matrix–vector) |
| `dot_product(u, v)` | Σ uᵢvᵢ (with conjugation of `u` for complex) |
| `transpose(a)` | transpose of a rank-2 array |
| `spread(a, dim, n)` | copy `a` n times along a new dimension |
| `pack(a, mask)` | rank-1 array of the elements where `mask` is true |
| `cshift(a, shift, dim)` / `eoshift` | circular / end-off shift |

With `dim=k`, a reduction collapses dimension `k`: `sum(scores, dim=2)` adds across columns, leaving one value per row.

:::quiz multi
For `integer :: m(2, 3) = reshape([1, 2, 3, 4, 5, 6], [2, 3])`, which statements are true?
- [x] `sum(m, dim=1)` is `[3, 7, 11]`
- [ ] `sum(m, dim=2)` is `[6, 15]`
- [x] `maxloc(m)` is `[2, 3]`
- [x] `m(2, :)` is `[2, 4, 6]`
- [ ] `count(m > 2)` is 3
> Column-major filling gives rows `[1 3 5]` and `[2 4 6]`. Summing over dim 1 adds down each column: 3, 7, 11. Over dim 2: 9 and 12. The maximum 6 is at row 2, column 3. Four elements exceed 2.
:::

:::exercise Sieve of Eratosthenes
In a module `sieve`, write a pure function `primes_up_to(n)` returning an integer array of all primes ≤ `n` (empty for `n < 2`). Use a logical array `is_p(2:n)`, mark multiples with **sections** `is_p(p*p:n:p) = .false.` for each `p` with `p*p ≤ n`, and return `pack` of the indices. Declare the result as `integer, allocatable :: primes(:)` (an allocatable result can have any size; Module 6 explains).

```fortran starter
module sieve
    implicit none
contains
    pure function primes_up_to(n) result(primes)
        integer, intent(in) :: n
        integer, allocatable :: primes(:)
        primes = [2, 3, 5]
        if (n < 0) primes = [integer ::]
    end function primes_up_to
end module sieve
```

```fortran solution
module sieve
    implicit none
contains
    pure function primes_up_to(n) result(primes)
        integer, intent(in) :: n
        integer, allocatable :: primes(:)
        logical :: is_p(2:max(n, 2))
        integer :: p, i
        if (n < 2) then
            primes = [integer ::]                 ! an empty integer array
            return
        end if
        is_p = .true.
        p = 2
        do while (p * p <= n)
            if (is_p(p)) is_p(p*p:n:p) = .false.  ! cross out multiples from p^2 on
            p = p + 1
        end do
        primes = pack([(i, i = 2, n)], is_p(2:n))
    end function primes_up_to
end module sieve
```

```fortran tests
program test_sieve
    use sieve
    use check_mod
    implicit none
    integer, allocatable :: p(:)
    call check_eq('primes up to 30', primes_up_to(30), [2, 3, 5, 7, 11, 13, 17, 19, 23, 29])
    call check_eq('none below 2', size(primes_up_to(1)), 0)
    call check_eq('just 2', primes_up_to(2), [2])
    p = primes_up_to(100000)
    call check_eq('9592 primes below 100000', size(p), 9592)
    call check_eq('largest prime below 100000', p(size(p)), 99991)
    call check_done()
end program test_sieve
```

**Line by line.** The logical array has custom bounds `2:n`, so `is_p(k)` answers "is k prime?" directly (`max(n, 2)` keeps the declaration valid when `n < 2`). For each prime `p`, the section `p*p:n:p` addresses every multiple of `p` from p² upwards in one statement; smaller multiples were already crossed out by smaller primes. Finally, `pack` keeps the numbers `2..n` where the mask is true. `[integer ::]` is a zero-size array constructor with an explicit type. The sieve finds all 9592 primes below 100 000 far faster than trial division (Module 3).
:::

## Challenge questions

**1.** `a(2:n) = a(1:n-1)` and the loop `do i = 2, n; a(i) = a(i-1); end do` look equivalent. What does each produce for `a = [1, 2, 3, 4]`?

:::answer Answer
The array assignment evaluates the whole right-hand side first: `a` becomes `[1, 1, 2, 3]` (a shift). The loop runs in order, so each element copies the *already updated* previous one: `a(2)=1`, then `a(3)=a(2)=1`, `a(4)=1`, giving `[1, 1, 1, 1]`. Array semantics are "as if all at once"; to get the shift with a loop, iterate backwards (`do i = n, 2, -1`).
:::

**2.** A NumPy user ports `for i in range(n): for j in range(n): s += a[i, j]` to Fortran literally, with `i` outer and `j` inner. Why is the Fortran version slow, and what are two fixes?

:::answer Answer
NumPy arrays are row-major by default, so the last index is contiguous and `j` inner is right there. Fortran is column-major: with `j` inner, consecutive accesses are `n` elements apart, so nearly every access touches a new cache line. Fixes: swap the loops (`j` outer, `i` inner), or use the whole-array intrinsic `s = sum(a)`, which the compiler implements in memory order. When interfacing with C or NumPy, remember that a C array `x[n][m]` corresponds to a Fortran `x(m, n)`.
:::

**3.** Why does `where (x > 0.0) y = log(x)` never produce a NaN, while `y = merge(log(x), 0.0, x > 0.0)` may raise floating-point exceptions?

:::answer Answer
In a `where` statement, elemental operations on the right-hand side are evaluated only for elements where the mask is true. `merge` is an ordinary function: both its arguments are evaluated in full before it chooses, so `log(x)` is computed for every element, including zero and negative ones (producing −∞ or NaN and setting IEEE exception flags, or stopping the program with FP traps enabled), even though those values are then discarded.
:::

## Module project: the Game of Life

**Goal.** Conway's Game of Life is a cellular automaton on a grid of live and dead cells. Each generation, a live cell with 2 or 3 live neighbours survives, a dead cell with exactly 3 live neighbours comes alive, and all other cells die or stay dead. Write it on a **torus** (the grid wraps around at the edges) using only whole-array operations:

- count each cell's eight neighbours with `cshift`;
- apply the rules with a single logical expression;
- start from a glider and an R-pentomino, run 100 generations, print the grid at a few times, and report the population;
- verify that the glider moves one cell diagonally every 4 generations.

:::answer Full solution with line-by-line explanation
```fortran
module life
    implicit none
    private
    public :: step, show, population

contains

    !> One generation on a torus: count neighbours by summing eight shifted copies.
    function step(alive) result(next)
        logical, intent(in) :: alive(:, :)
        logical :: next(size(alive, 1), size(alive, 2))
        integer :: n(size(alive, 1), size(alive, 2)), cells(size(alive, 1), size(alive, 2))
        integer :: di, dj

        cells = merge(1, 0, alive)                 ! logical -> 0/1
        n = 0
        do dj = -1, 1
            do di = -1, 1
                if (di == 0 .and. dj == 0) cycle
                n = n + cshift(cshift(cells, di, dim=1), dj, dim=2)
            end do
        end do
        next = (alive .and. (n == 2 .or. n == 3)) .or. (.not. alive .and. n == 3)
    end function step

    subroutine show(alive, title)
        logical, intent(in) :: alive(:, :)
        character(*), intent(in) :: title
        integer :: i
        print '(a)', title
        do i = 1, size(alive, 1)
            print '(*(a))', merge('#', '.', alive(i, :))       ! one row; (*(a)) repeats the descriptor
        end do
    end subroutine show

    integer function population(alive)
        logical, intent(in) :: alive(:, :)
        population = count(alive)
    end function population

end module life

program game_of_life
    use life
    implicit none
    integer, parameter :: rows = 12, cols = 30
    logical :: board(rows, cols), glider_board(rows, cols), moved(rows, cols)
    integer :: gen

    ! A glider in the top-left corner and an R-pentomino further right
    board = .false.
    board(1, 2) = .true.; board(2, 3) = .true.; board(3, 1:3) = .true.          ! glider
    board(5, 21:22) = .true.; board(6, 20:21) = .true.; board(7, 21) = .true.   ! R-pentomino

    call show(board, 'generation 0')
    do gen = 1, 100
        board = step(board)
        if (gen == 4 .or. gen == 30 .or. gen == 100) then
            call show(board, '')
            print '(a, i0, a, i0)', 'generation ', gen, ': population ', population(board)
        end if
    end do

    ! Check: after 4 generations a glider is the same shape moved one cell down and right
    glider_board = .false.
    glider_board(1, 2) = .true.; glider_board(2, 3) = .true.; glider_board(3, 1:3) = .true.
    moved = glider_board
    do gen = 1, 4
        moved = step(moved)
    end do
    print '(/, a, l1)', 'glider moved by (+1, +1) after 4 generations: ', &
        all(moved .eqv. cshift(cshift(glider_board, -1, dim=1), -1, dim=2))
end program game_of_life
```

**Counting neighbours without loops over cells.** `cshift(a, s, dim)` shifts an array circularly along one dimension: element `i` of the result is element `i + s` of the input, wrapping around at the ends, which is exactly what a torus needs. Shifting the 0/1 grid by every `(di, dj)` except `(0, 0)` and adding the eight shifted copies gives, for every cell at once, its number of live neighbours. The only loops are over the 8 directions, not over the cells.

**The rules** become one logical expression on whole arrays: survive with 2 or 3 neighbours, be born with exactly 3. `next` is computed from `alive` without modifying it, so every cell sees the *old* generation, which is essential; updating cells in place one at a time would be a bug.

**Printing** uses `merge('#', '.', row)` to turn a logical row into characters, and the format `(*(a))`, whose `*` repeats the edit descriptor as often as needed.

**The glider test** compares the board after 4 steps with the original shifted one cell down and right. `cshift(…, -1, dim=1)` moves the contents one place towards higher row indices. `.eqv.` compares logicals element by element, and `all` reduces the result.

**The R-pentomino** is a famous five-cell pattern that grows chaotically for over 1000 generations on an infinite grid; on this small torus it soon interacts with its own wrapped-around debris and with the glider.

**Extensions.** Read an initial pattern from a file in the standard RLE or plain-text format; use a fixed (non-wrapping) boundary with `eoshift`; detect when the board reaches a still life or a cycle by remembering previous boards; time the whole-array version against a double loop over cells, then against a version that counts neighbours with array sections instead of `cshift`.
:::
