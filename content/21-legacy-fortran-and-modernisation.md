---
title: Legacy Fortran and Modernisation
part: Part IV · Software Engineering
focus: ★★☆ Important
time: 8 h
summary: Reading FORTRAN 77 and older code: fixed-form source and its columns, implicit typing, DOUBLE PRECISION and REAL*8, labelled DO loops and CONTINUE, GOTO, arithmetic and computed IF/GOTO, COMMON blocks, EQUIVALENCE, DATA, statement functions, ENTRY, assumed-size and adjustable arrays, INCLUDE; why these features are dangerous; a safe modernisation workflow (characterisation tests first, mechanical conversion, then refactoring) and the tools that help; replacing COMMON with modules, GOTO with structured loops, work arrays with allocatables. Project: modernising a FORTRAN 77 heat-equation solver step by step, with a regression test proving the results are bit-for-bit identical.
---

A great deal of the world's scientific software was written in FORTRAN 77 or earlier and is still in daily use: weather and climate models, quantum chemistry and nuclear engineering codes, LINPACK, LAPACK, MINPACK, QUADPACK. Sooner or later you'll read, call, debug or modernise such code. This module teaches you to read the old dialect, explains why its features are risky, and shows how to modernise without changing the answers.

## 21.1 Fixed-form source

Until Fortran 90, source code was laid out in **fixed form**, a legacy of 80-column punched cards:

| Columns | Meaning |
|---|---|
| 1 | `C`, `c` or `*`: the whole line is a comment |
| 1–5 | an optional numeric **statement label** |
| 6 | any character except blank or 0: this line **continues** the previous one |
| 7–72 | the statement |
| 73–80 | ignored (once used for card sequence numbers) |

Blanks are insignificant (`DO 10 I = 1, N` could be written `DO10I=1,N`), and everything after column 72 is silently dropped, a classic source of bugs when a long line is edited. In this course, blocks marked **legacy** are compiled with `-std=legacy -ffixed-form`:

```fortran legacy
C     A FORTRAN 77 PROGRAM: SUM OF THE FIRST N SQUARES
      PROGRAM SQUARES
      INTEGER N, I
      DOUBLE PRECISION S
      PARAMETER (N = 10)
      S = 0.0D0
      DO 10 I = 1, N
         S = S + DBLE(I)**2
   10 CONTINUE
      WRITE (*, 100) N, S
  100 FORMAT (' SUM OF SQUARES UP TO ', I3, ' = ', F10.1)
      END
```

Upper case was traditional (early card punches had no lower case); Fortran was always case-insensitive. Notice the labelled `DO 10 … 10 CONTINUE` loop and the separate labelled `FORMAT` statement.

## 21.2 The old features, and why they're dangerous

```fortran warn legacy
C     IMPLICIT TYPING: I-N ARE INTEGERS, EVERYTHING ELSE IS REAL
      PROGRAM IMPLCT
      ITERS = 3
      TOTAL = 0.0
      DO 20 K = 1, ITERS
         TOTAL = TOTAL + 1.0 / K
   20 CONTINUE
      RESULT = TOTL + 1.0
      PRINT *, 'TOTAL =', TOTAL, '  RESULT =', RESULT
      END
```

`TOTL` is a typo for `TOTAL`, but with implicit typing it's simply a new real variable, uninitialised. The program compiles and prints a wrong `RESULT` (here 1.0, from whatever was in memory; gfortran's `-Wall` happens to warn that `totl` may be used uninitialised, but only because this program is tiny). `implicit none` turns that typo into a compile-time error, which is why every modern program starts with it.

The main legacy features and their modern replacements:

| Legacy feature | Problem | Modern replacement |
|---|---|---|
| Implicit typing | typos create new variables | `implicit none` |
| `REAL*8`, `DOUBLE PRECISION` | non-standard / inflexible precision | `real(dp)` with a kind parameter |
| `COMMON /BLK/ A, B, N` | global data matched by **position**: a different declaration in each routine silently misaligns it | module variables, or better, arguments and derived types |
| `EQUIVALENCE (A, IB)` | two names for the same memory, even of different types | `transfer`, pointers, or nothing |
| `GOTO`, arithmetic `IF (X) 10, 20, 30`, computed `GOTO (10, 20) K` | spaghetti control flow | `if`, `select case`, `do`, `exit`, `cycle` |
| Labelled `DO 10 … 10 CONTINUE`, shared termination labels | easy to misnest | `do … end do` |
| Statement functions `F(X) = X**2 + 1` | confusing, deleted in Fortran 2018 | internal or module procedures |
| `ENTRY` | multiple entry points into one routine | separate procedures |
| Assumed-size `A(*)`, adjustable `A(N)` | no bounds checking, sizes passed separately | assumed-shape `a(:)` |
| Work arrays passed in (`WORK(LWORK)`) | the caller must compute sizes | allocatable local arrays |
| `DATA` and initialised variables | implicitly `SAVE`d | `parameter`, or explicit initialisation code |
| External procedures, no interfaces | argument mismatches go undetected | modules |
| `INCLUDE 'common.inc'` | textual copying of declarations | `use` a module |

### COMMON blocks: the most dangerous feature

```fortran warn legacy
C     COMMON BLOCKS ARE MATCHED BY POSITION, NOT BY NAME
      PROGRAM CMN
      DOUBLE PRECISION X, Y
      INTEGER N
      COMMON /PARAMS/ X, Y, N
      X = 1.5D0
      Y = 2.5D0
      N = 7
      CALL SHOW
      END

      SUBROUTINE SHOW
C     THE SAME BLOCK, DECLARED DIFFERENTLY: N IS NOW WHERE Y WAS
      DOUBLE PRECISION X
      INTEGER N
      COMMON /PARAMS/ X, N
      PRINT *, 'X =', X, '  N =', N
      END
```

Each routine declares its own view of the shared memory. In `SHOW`, `N` occupies the bytes where the main program stored the double `Y`, so it prints 0: the low 4 bytes of the double 2.5 happen to be all zero bits. gfortran warns here that the named COMMON block has different sizes in the two declarations, but only because both routines are in one file; with separate files no compiler can see it. Large legacy codes kept COMMON declarations consistent by putting them in `INCLUDE` files; any routine that declared one by hand was a time bomb.

## 21.3 Spaghetti control flow

Before structured loops, many algorithms were written with labels and jumps. Here is a FORTRAN 66-style bisection, with an **arithmetic IF** (branch to the first, second or third label when the expression is negative, zero or positive):

```fortran legacy
C     ROOT OF X**3 - 2 BY BISECTION, OLD STYLE
      PROGRAM BISECT
      DOUBLE PRECISION A, B, C, FA, FC, F, X
      F(X) = X**3 - 2.0D0
      A = 0.0D0
      B = 2.0D0
      FA = F(A)
      ITER = 0
   10 C = 0.5D0 * (A + B)
      FC = F(C)
      ITER = ITER + 1
      IF (B - A .LT. 1.0D-12) GOTO 40
      IF (FA * FC) 20, 40, 30
   20 B = C
      GOTO 10
   30 A = C
      FA = FC
      GOTO 10
   40 WRITE (*, 100) C, ITER
  100 FORMAT (' ROOT = ', F16.12, '   ITERATIONS = ', I3)
      END
```

`F(X) = …` is a **statement function**, a one-line function definition inside the program unit, and `ITER` is an implicitly typed integer. Reading the flow requires tracing every label. The equivalent modern code makes the loop structure, the exit condition and the bracket update visible at a glance:

```fortran
program bisect_modern
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: a, b, c, fa, fc
    integer :: iter
    a = 0.0_dp
    b = 2.0_dp
    fa = f(a)
    iter = 0
    do
        c = 0.5_dp * (a + b)
        fc = f(c)
        iter = iter + 1
        if (b - a < 1.0e-12_dp .or. .not. abs(fc) > 0.0_dp) exit
        if ((fa > 0.0_dp) .eqv. (fc > 0.0_dp)) then
            a = c
            fa = fc
        else
            b = c
        end if
    end do
    print '(a, f16.12, a, i3)', ' root = ', c, '   iterations = ', iter
contains
    pure real(dp) function f(x)
        real(dp), intent(in) :: x
        f = x**3 - 2.0_dp
    end function f
end program bisect_modern
```

Both print the cube root of 2, 1.259921049895, after 42 iterations. Note that the original's `FA * FC` can overflow or underflow for extreme function values; the modern version compares signs instead.

:::quiz single
What does the legacy statement `IF (X - 1.0) 10, 20, 30` do when X = 0.5?
- [x] Jumps to the statement labelled 10
- [ ] Jumps to the statement labelled 20
- [ ] Jumps to the statement labelled 30
- [ ] Executes statement 10, then 20, then 30
> An arithmetic IF jumps to the first label if the expression is negative, the second if it is zero, the third if it is positive. X − 1.0 = −0.5 is negative, so control goes to 10. In modern code: an `if … else if … else` on the sign.
:::

:::quiz multi
Which statements about legacy Fortran are correct?
- [x] In fixed form, characters after column 72 are ignored without any error
- [x] Without `implicit none`, a misspelled variable name silently becomes a new variable
- [ ] COMMON blocks are matched by variable name, so different declarations in different routines are safe
- [x] A variable initialised in its declaration or with `DATA` keeps its value between calls (it is implicitly saved)
- [ ] Statement functions are still part of the current Fortran standard
> COMMON is matched by position (storage sequence). Statement functions were made obsolescent in Fortran 95 and deleted in Fortran 2018 (compilers still accept them with legacy options).
:::

## 21.4 A safe modernisation workflow

Rewriting a working code from scratch is tempting and usually a mistake: the old code encodes decades of fixes and special cases that nobody remembers. Modernise **incrementally**, keeping the code working at every step:

1. **Characterisation tests first.** Before touching anything, record what the code does now: run it on representative inputs and save the outputs. These **regression tests** define "unchanged". Bit-for-bit comparison is the strongest check, valid as long as you don't reorder floating-point operations.
2. **Put it under version control** (git), so every step can be reviewed and reverted.
3. **Compile with a modern compiler and strict warnings** (`-std=legacy -Wall`), and fix what they reveal. Run with `-fcheck=all`: old codes often contain out-of-bounds accesses that happened to work.
4. **Mechanical conversion**: fixed form to free form (tools: `findent`, `fprettify`, the commercial `fpt` and Polyhedron's `plusFORT`); lower case; `implicit none` with explicit declarations (`-fimplicit-none` shows which are missing).
5. **Wrap, don't rewrite**: put existing routines into modules (instant interface checking for every call), then replace COMMON blocks with module variables, then with arguments or derived types.
6. **Refactor structure**: GOTO loops into `do` loops, arithmetic IF into `if`/`select case`, work arrays into allocatables, assumed-size into assumed-shape arrays. Rerun the regression tests after *each* change.
7. **Only then** change algorithms or add features, with new tests.

:::exercise Modernise a legacy routine
The FORTRAN 77 subroutine below computes the mean and the sample standard deviation of `N` values, using a GOTO loop, implicit typing, a work array and an error flag:

```text
      SUBROUTINE STATS(X, N, XMEAN, XSTD, IERR)
      DIMENSION X(*)
      IERR = 0
      IF (N .LT. 2) THEN
         IERR = 1
         RETURN
      END IF
      S = 0.0
      I = 1
   10 S = S + X(I)
      I = I + 1
      IF (I .LE. N) GOTO 10
      XMEAN = S / N
      S = 0.0
      DO 20 I = 1, N
   20 S = S + (X(I) - XMEAN)**2
      XSTD = SQRT(S / (N - 1))
      RETURN
      END
```

Write the modern equivalent in a module `modern_stats`: `subroutine stats(x, xmean, xstd, ierr)` with an assumed-shape `real(dp), intent(in) :: x(:)` (no N argument), explicit `intent`s, `real(dp)` throughout and whole-array expressions instead of loops. Keep the behaviour: `ierr = 1` (and the outputs set to 0) when there are fewer than two values.

```fortran starter
module modern_stats
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine stats(x, xmean, xstd, ierr)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: xmean, xstd
        integer, intent(out) :: ierr
        xmean = sum(x)
        xstd = 0.0_dp
        ierr = 0
    end subroutine stats
end module modern_stats
```

```fortran solution
module modern_stats
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine stats(x, xmean, xstd, ierr)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: xmean, xstd
        integer, intent(out) :: ierr
        integer :: n
        n = size(x)
        xmean = 0.0_dp
        xstd = 0.0_dp
        ierr = 0
        if (n < 2) then
            ierr = 1
            return
        end if
        xmean = sum(x) / n
        xstd = sqrt(sum((x - xmean)**2) / (n - 1))
    end subroutine stats
end module modern_stats
```

```fortran tests
program test_modern_stats
    use modern_stats
    use check_mod
    implicit none
    real(dp) :: m, s
    integer :: ierr
    call stats([2.0_dp, 4.0_dp, 4.0_dp, 4.0_dp, 5.0_dp, 5.0_dp, 7.0_dp, 9.0_dp], m, s, ierr)
    call check_eq('no error', ierr, 0)
    call check_close('mean', m, 5.0_dp, 1.0e-14_dp)
    call check_close('sample standard deviation', s, sqrt(32.0_dp / 7.0_dp), 1.0e-14_dp)
    call stats([1.0_dp], m, s, ierr)
    call check_eq('one value is an error', ierr, 1)
    call check_close('outputs zeroed on error', [m, s], [0.0_dp, 0.0_dp], 0.0_dp)
    call stats([3.0_dp, 3.0_dp, 3.0_dp], m, s, ierr)
    call check_close('constant data: zero spread', s, 0.0_dp, 0.0_dp)
    call check_done()
end program test_modern_stats
```

**Line by line.** The size comes from the array itself (`size(x)`), so a caller can't pass an N that disagrees with the data, a common source of out-of-bounds errors in legacy code (`DIMENSION X(*)` gives the compiler no size to check against). The GOTO loop and the labelled DO loop become `sum(x)` and `sum((x - xmean)**2)`. The original computed in default `REAL` (single precision) because of implicit typing, so the modernised routine's results differ in the 7th digit: here the change of precision is intended, but in a real modernisation you'd make it a separate, deliberate step with its own regression check. The outputs are explicitly zeroed on error; the original left them undefined, which `intent(out)` would make visible.
:::

:::exercise From COMMON to a derived type
Legacy random-number generators typically kept their state in a COMMON block, so every part of the program shared (and could clobber) one sequence:

```text
      FUNCTION RAN()
      COMMON /RSEED/ ISEED
      ISEED = MOD(16807 * ISEED, 2147483647)
      RAN = REAL(ISEED) / 2147483647.0
      END
```

(This is the Park–Miller "minimal standard" generator; on 32-bit integers the product overflows, and the original had to use Schrage's trick to avoid that.) Modernise it in a module `minstd`: a type `minstd_t` with an `integer(int64)` component `seed` (default 1) and a type-bound function `next_int()` that advances the state as seed ← 16807·seed mod (2³¹ − 1) and returns it, plus `next_real()` returning seed/(2³¹ − 1). With 64-bit arithmetic the product never overflows. Each object is an independent stream.

```fortran starter
module minstd
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    implicit none
    type :: minstd_t
        integer(int64) :: seed = 1
    contains
        procedure :: next_int, next_real
    end type minstd_t
contains
    integer(int64) function next_int(self)
        class(minstd_t), intent(inout) :: self
        self%seed = self%seed + 1
        next_int = self%seed
    end function next_int

    real(dp) function next_real(self)
        class(minstd_t), intent(inout) :: self
        next_real = real(self%next_int(), dp)
    end function next_real
end module minstd
```

```fortran solution
module minstd
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    implicit none
    integer(int64), parameter :: modulus = 2147483647_int64, multiplier = 16807_int64
    type :: minstd_t
        integer(int64) :: seed = 1
    contains
        procedure :: next_int, next_real
    end type minstd_t
contains
    integer(int64) function next_int(self)
        class(minstd_t), intent(inout) :: self
        self%seed = mod(multiplier * self%seed, modulus)     ! < 2^46: no overflow in int64
        next_int = self%seed
    end function next_int

    real(dp) function next_real(self)
        class(minstd_t), intent(inout) :: self
        next_real = real(self%next_int(), dp) / real(modulus, dp)
    end function next_real
end module minstd
```

```fortran tests
program test_minstd
    use minstd
    use check_mod
    implicit none
    type(minstd_t) :: a, b
    integer(int64) :: v
    integer :: i
    real(dp) :: r
    call check_eq('first value from seed 1', a%next_int(), 16807_int64)
    call check_eq('second value', a%next_int(), 282475249_int64)
    a = minstd_t(seed=1)
    do i = 1, 10000
        v = a%next_int()
    end do
    call check_eq('10000th value (Park and Miller check)', v, 1043618065_int64)
    b = minstd_t(seed=42)
    r = b%next_real()
    call check('real in (0, 1)', r > 0.0_dp .and. r < 1.0_dp)
    call check_eq('streams are independent', a%next_int(), mod(16807_int64 * 1043618065_int64, 2147483647_int64))
    call check_done()
end program test_minstd
```

**Line by line.** The state moves from a COMMON block into a component, so each `minstd_t` object is an independent generator: two parts of a program (or two threads, Module 23) can't disturb each other's sequences. 16807 × (2³¹ − 1) is below 2⁴⁶, so the product fits easily in a 64-bit integer, and Schrage's factorisation trick, needed with 32-bit integers, is unnecessary. The test checks the published reference value: starting from seed 1, the 10 000th output must be 1043618065, the check Park and Miller proposed for verifying implementations. (MINSTD is fine for teaching but far too weak for serious Monte Carlo work; Module 18 discusses modern generators.)
:::

## 21.5 Calling legacy libraries from modern code

You don't have to modernise a well-tested library to use it safely. Write a module with **interface blocks** for its routines (as in Module 15 for LAPACK), and add thin **wrappers** that hide the legacy conventions:

```fortran norun
module solve_wrapper
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    interface                                          ! the F77 routine, described exactly
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            integer, intent(in) :: n, nrhs, lda, ldb
            double precision, intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
contains
    function solve(a, b) result(x)                     ! the modern face: no sizes, no work arrays
        real(dp), intent(in) :: a(:, :), b(:)
        real(dp) :: x(size(b))
        real(dp) :: lu(size(a, 1), size(a, 2))
        integer :: ipiv(size(b)), info
        lu = a                                         ! dgesv overwrites its input
        x = b
        call dgesv(size(b), 1, lu, size(lu, 1), ipiv, x, size(x), info)
        if (info /= 0) error stop 'solve: matrix is singular'
    end function solve
end module solve_wrapper
```

The wrapper computes the leading dimensions, allocates the pivot array, protects the caller's matrix from being overwritten, and turns the `info` code into an error. Everything outside the module sees `x = solve(a, b)`.

## Challenge questions

**1.** A legacy code produces different results after you add `implicit none` and declare all variables, although you believe you changed nothing else. What might have happened?

:::answer Answer
Most likely a variable's type changed. Under implicit typing, a variable such as `KAPPA` or `MASS` (starting with I–N) was an *integer*, so assignments truncated it, or a variable such as `TEMP` was *single precision* even though the code was meant to be double. Declaring it as you believed it was meant to be changes the arithmetic. Another possibility: a typo variable that was silently created (and zero, or garbage) is now an error you "fixed" by declaring it, changing behaviour. Compare the implicit types with your declarations (`-fimplicit-none` lists every undeclared name), and treat any intended change of type as a separate, tested step.
:::

**2.** Why do characterisation (regression) tests come *before* refactoring in a modernisation project, even if nobody knows whether the old results are correct?

:::answer Answer
Refactoring means changing the structure without changing the behaviour. To know the behaviour hasn't changed, you need a record of what it was, whether or not it's correct. With such tests every step can be verified (and bisected when something breaks), and genuine bug fixes become deliberate, visible changes of the reference results instead of accidents. Without them, a "cleanup" can silently alter results that papers or forecasts depend on.
:::

**3.** A FORTRAN 77 routine has `DIMENSION A(1)` for an array argument and indexes it up to `A(N)`. Why did that work, and what happens with `-fcheck=bounds`?

:::answer Answer
Before assumed-size arrays (`A(*)`) were standardised in FORTRAN 77, a common idiom was to declare array dummies with size 1: arguments are passed by address, so the routine simply accesses memory beyond the first element, which belongs to the caller's real array. It "works" because nothing checks the bounds. With `-fcheck=bounds` the compiler takes the declaration at its word, and the first access to `A(2)` is reported as out of bounds. The fix is to declare `A(*)` (legacy) or, better, `a(:)` in a module procedure.
:::

## Module project: modernising a heat-equation solver

**Goal.** Below is a small FORTRAN 77 program that solves the 1-D heat equation u_t = κ u_xx on [0, 1] with the explicit FTCS scheme, using a COMMON block, implicit typing, a GOTO-driven time loop, an arithmetic IF and labelled DO loops. Modernise it in steps, and prove with a regression check that the final version prints **exactly the same digits**.

The original:

```fortran legacy
C     HEAT EQUATION, FTCS SCHEME, FORTRAN 77 STYLE
      PROGRAM HEAT
      PARAMETER (NX = 21)
      DOUBLE PRECISION U(NX), UNEW(NX), DX, DT, KAPPA, T, TEND
      COMMON /GRID/ DX, DT, KAPPA
      KAPPA = 1.0D0
      DX = 1.0D0 / (NX - 1)
      DT = 0.4D0 * DX**2 / KAPPA
      TEND = 0.1D0
      CALL INIT(U, NX)
      T = 0.0D0
      NSTEP = 0
   10 IF (T + DT - TEND) 20, 20, 50
   20 CALL STEP(U, UNEW, NX)
      DO 30 I = 1, NX
         U(I) = UNEW(I)
   30 CONTINUE
      T = T + DT
      NSTEP = NSTEP + 1
      GOTO 10
   50 WRITE (*, 100) NSTEP, T
  100 FORMAT (' STEPS = ', I5, '   T = ', F10.6)
      DO 60 I = 1, NX, 5
         WRITE (*, 110) (I - 1) * DX, U(I)
   60 CONTINUE
  110 FORMAT (2F20.15)
      END

      SUBROUTINE INIT(U, N)
      DOUBLE PRECISION U(N), X, PI
      PI = 4.0D0 * ATAN(1.0D0)
      DO 10 I = 1, N
         X = DBLE(I - 1) / DBLE(N - 1)
         U(I) = SIN(PI * X)
   10 CONTINUE
      RETURN
      END

      SUBROUTINE STEP(U, UNEW, N)
      DOUBLE PRECISION U(N), UNEW(N), DX, DT, KAPPA, R
      COMMON /GRID/ DX, DT, KAPPA
      R = KAPPA * DT / DX**2
      UNEW(1) = 0.0D0
      UNEW(N) = 0.0D0
      DO 10 I = 2, N - 1
         UNEW(I) = U(I) + R * (U(I+1) - 2.0D0 * U(I) + U(I-1))
   10 CONTINUE
      RETURN
      END
```

:::answer Full solution with line-by-line explanation
The modernised program, after all steps:

```fortran
module heat_ftcs
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, grid_t, init_sine, ftcs_step

    type :: grid_t                                   ! replaces COMMON /GRID/
        integer :: nx
        real(dp) :: dx, dt, kappa
    end type grid_t

contains

    pure subroutine init_sine(u)
        real(dp), intent(out) :: u(:)
        real(dp) :: x, pi
        integer :: i, n
        n = size(u)
        pi = 4.0_dp * atan(1.0_dp)                   ! kept exactly as in the original
        do i = 1, n
            x = real(i - 1, dp) / real(n - 1, dp)
            u(i) = sin(pi * x)
        end do
    end subroutine init_sine

    pure subroutine ftcs_step(g, u)
        type(grid_t), intent(in) :: g
        real(dp), intent(inout) :: u(:)
        real(dp) :: r, unew(size(u))
        integer :: n
        n = size(u)
        r = g%kappa * g%dt / g%dx**2
        unew(1) = 0.0_dp
        unew(n) = 0.0_dp
        unew(2:n - 1) = u(2:n - 1) + r * (u(3:n) - 2.0_dp * u(2:n - 1) + u(1:n - 2))
        u = unew
    end subroutine ftcs_step

end module heat_ftcs

program heat
    use heat_ftcs
    implicit none
    type(grid_t) :: g
    real(dp), allocatable :: u(:)
    real(dp) :: t, t_end
    integer :: n_steps, i

    g%nx = 21
    g%kappa = 1.0_dp
    g%dx = 1.0_dp / (g%nx - 1)
    g%dt = 0.4_dp * g%dx**2 / g%kappa
    t_end = 0.1_dp
    allocate (u(g%nx))
    call init_sine(u)

    t = 0.0_dp
    n_steps = 0
    do while (t + g%dt - t_end <= 0.0_dp)           ! the arithmetic IF: continue while <= 0
        call ftcs_step(g, u)
        t = t + g%dt
        n_steps = n_steps + 1
    end do

    write (*, '(a, i5, a, f10.6)') ' STEPS = ', n_steps, '   T = ', t
    do i = 1, g%nx, 5
        write (*, '(2f20.15)') (i - 1) * g%dx, u(i)
    end do
end program heat
```

Run both versions: they print identical lines, digit for digit.

**Step 1, characterisation.** Run the original and save its output as the reference. Every later step must reproduce it exactly. Bit-for-bit agreement is achievable here because the refactorings below preserve the order of every floating-point operation.

**Step 2, compile strictly.** `-std=legacy -Wall -fcheck=all` on the original reveals no bounds errors. Then convert to free form and add `implicit none`; the implicitly typed integers `NX`, `NSTEP`, `I` and `N` must be declared, and since they were integers anyway, nothing changes.

**Step 3, COMMON to a derived type.** The `/GRID/` block becomes `type(grid_t)`, passed explicitly to `ftcs_step`. Now each routine's dependencies are visible in its argument list, and nothing can misalign the shared data. (An intermediate step, a module with the three variables, would also be valid.)

**Step 4, control flow.** `10 IF (T + DT - TEND) 20, 20, 50` jumps to 20 (continue) when the expression is negative or zero and to 50 (stop) when it's positive: a `do while (t + g%dt - t_end <= 0)` loop. The expression is kept in exactly the original form: rewriting it as `t + dt <= t_end` would be mathematically equivalent but could round differently and change the number of steps.

**Step 5, arrays.** The copy loop `DO 30` disappears into `ftcs_step`, which updates `u` in place via a local `unew`. The stencil loop becomes one array expression with shifted sections. Each element is computed with the same operations in the same order as before, so the results stay bit-identical. Fixed-size arrays become allocatable, sized from the grid.

**Step 6, interfaces and purity.** Both routines are in a module, so every call is checked; both are `pure`, with `intent`s, documenting that they have no side effects. The constant π is still computed as 4·atan(1) rather than `acos(-1.0_dp)`, because the two may differ in the last bit and the regression test would (rightly) report it. Changing it is a separate decision for later, with a deliberately updated reference.

**A rounding surprise, preserved.** Both versions stop after 99 steps at t = 0.099, not 100 steps at t = 0.1: with dt = 0.001, the sum t + dt − t_end at the 100th test is a tiny *positive* number (accumulated rounding in t), so the loop ends one step early. A faithful modernisation reproduces this; a "cleaner" loop over a precomputed number of steps would not, and the regression test would catch it. Whether to fix it (by counting steps with an integer, `n_steps = nint(t_end / dt)`) is a deliberate later decision.

**Physics check.** The exact solution is u = e^(−π²κt) sin(πx); at t = 0.099 its peak is e^(−0.977) ≈ 0.376, and FTCS with r = 0.4 gives 0.3753, about 0.3% low, a good additional test to keep after modernisation.

**Extensions.** Replace FTCS by Crank–Nicolson with the Thomas solver of Module 15 (that changes the results, so update the reference deliberately); add a namelist input file for the parameters (Module 13); write the regression check as a test program that runs both versions and compares their output files automatically.
:::
