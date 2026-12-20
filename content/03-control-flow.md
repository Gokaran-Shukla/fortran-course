---
title: Control Flow
part: Part I · Foundations
focus: ★★★ Core
time: 7 h
summary: Making decisions with if, else if and else; select case for integers, characters and ranges; counted do loops, steps, negative steps and zero-trip loops; the rules for loop variables; do while and unbounded loops with exit; cycle; named constructs to leave nested loops; the block construct for local variables; convergence loops with iteration limits and tolerances; why real-valued loop counters were removed. Project: a logistic-map explorer that classifies long-term behaviour (fixed points, cycles, chaos) across a range of growth rates.
---

Programs become interesting when they decide and repeat. Fortran's control constructs are simple and readable: every block construct has an explicit `end`, and constructs can be named so that the code says exactly which loop it is leaving. This module covers all of them, with an eye on the loop that matters most in scientific computing: iterate until converged, but never forever.

## 3.1 if, else if, else

```fortran
program classify_reynolds
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: density, speed, length, viscosity, re

    density = 1000.0_dp      ! water, kg/m^3
    speed = 0.05_dp          ! m/s
    length = 0.02_dp         ! pipe diameter, m
    viscosity = 1.0e-3_dp    ! Pa s
    re = density * speed * length / viscosity

    if (re < 2300.0_dp) then
        print '(a, f0.1, a)', 'Re = ', re, ': laminar flow'
    else if (re < 4000.0_dp) then
        print '(a, f0.1, a)', 'Re = ', re, ': transitional flow'
    else
        print '(a, f0.1, a)', 'Re = ', re, ': turbulent flow'
    end if

    if (re > 1.0e5_dp) print *, 'very high Reynolds number'   ! one-line form: a single statement, no then/end if
end program classify_reynolds
```

The conditions are tested in order and the first true one wins. Change `speed` to `0.15` and `0.5` and run again.

## 3.2 select case

When one integer, character or logical expression chooses between many branches, `select case` is clearer than a chain of `else if`s:

```fortran
program grades
    implicit none
    integer :: score
    character(len=1) :: command

    score = 73
    select case (score)
    case (90:)            ! 90 or more
        print *, 'A'
    case (80:89)
        print *, 'B'
    case (70:79)
        print *, 'C'
    case (0:69)
        print *, 'below C'
    case default          ! anything else (negative scores)
        print *, 'invalid score'
    end select

    command = 'q'
    select case (command)
    case ('r', 'R')
        print *, 'run'
    case ('a':'p')        ! a range of characters
        print *, 'some other command'
    case ('q', 'Q')
        print *, 'quit'
    case default
        print *, 'unknown command'
    end select
end program grades
```

Each case lists values or ranges (`lo:hi`, `:hi`, `lo:`), the ranges must not overlap, and at most one branch runs. Unlike C's `switch`, there is no fall-through. `select case` works only with integers, characters and logicals, not reals: classify reals with `if`.

:::quiz single
What does `select case (n)` with `case (:0)`, `case (1:9)` and `case default` print branches for, when `n = 10`?
- [ ] `case (:0)`, because 10 ends in 0
- [ ] `case (1:9)`, because ranges include the next value
- [x] `case default`
- [ ] Nothing: it's an error to have no matching range
> `:0` means "0 or less" and `1:9` means 1 to 9 inclusive, so 10 matches neither and goes to `case default`. Without a default, no branch would run, which is legal.
:::

## 3.3 Counted do loops

```fortran warn
program counted_loops
    implicit none
    integer :: i, total

    do i = 1, 5                    ! i = 1, 2, 3, 4, 5
        write (*, '(i3)', advance='no') i
    end do
    print *

    do i = 10, 1, -3               ! a step: 10, 7, 4, 1
        write (*, '(i3)', advance='no') i
    end do
    print *

    do i = 5, 1                    ! start > end with a positive step: zero iterations
        print *, 'never printed'
    end do

    total = 0
    do i = 1, 100
        total = total + i
    end do
    print '(a, i0, a, i0)', 'sum 1..100 = ', total, ';  after the loop, i = ', i   ! 101
end program counted_loops
```

`do i = start, end, step` computes the **number of iterations once, before the loop starts**: `max(0, (end − start + step) / step)`. Rules worth knowing:

- You **must not change** the loop variable inside the loop (the compiler rejects it).
- Changing `end` or `step` variables inside the loop doesn't change the number of iterations.
- After a loop that completes normally, the loop variable holds the first value that was *not* used (101 above).
- The loop variable must be an integer. **Real loop counters** (`do x = 0.0, 1.0, 0.1`) were deleted from the language in Fortran 95, because rounding made the number of iterations unpredictable. Loop over an integer and compute the real: `x = i * dx`.

gfortran even warns (`-Wzerotrip`) that the third loop will never run, because it can see the constant bounds; with variable bounds, zero-trip loops are normal and silent. `write (*, '(i3)', advance='no')` prints without starting a new line; `print *` with nothing after it ends the line.

## 3.4 Loops that end on a condition

Many scientific loops run "until converged". Fortran has two forms:

```fortran
program babylonian_sqrt
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: a = 2.0_dp, tol = 1.0e-14_dp
    integer, parameter :: max_iter = 50
    real(dp) :: x, x_new
    integer :: iter

    ! Form 1: do while (condition)
    x = a
    iter = 0
    do while (abs(x * x - a) > tol * a .and. iter < max_iter)
        x = 0.5_dp * (x + a / x)
        iter = iter + 1
    end do
    print '(a, f18.15, a, i0, a)', 'do while: sqrt(2) = ', x, ' after ', iter, ' iterations'

    ! Form 2 (preferred): a counted loop with an exit, so it can never run forever
    x = a
    do iter = 1, max_iter
        x_new = 0.5_dp * (x + a / x)
        if (abs(x_new - x) <= tol * abs(x_new)) exit     ! converged: leave the loop
        x = x_new
    end do
    if (iter > max_iter) then
        print *, 'WARNING: did not converge'
    else
        print '(a, f18.15, a, i0, a)', 'do + exit: sqrt(2) = ', x_new, ' after ', iter, ' iterations'
    end if
    print '(a, es10.2)', 'error: ', abs(x_new - sqrt(a))
end program babylonian_sqrt
```

The second form is the robust pattern for iterative methods:

1. a **counted** loop with a maximum number of iterations, so a method that diverges or oscillates can't hang the program;
2. a **relative** convergence test (`|xₙ₊₁ − xₙ| ≤ tol·|xₙ₊₁|`), which works whatever the scale of the answer;
3. a check **after** the loop: if the counter went past the limit, the method didn't converge, and you must say so rather than silently return the last guess.

Newton's method for √a (the Babylonian method) doubles the number of correct digits per iteration, which is why it converges in 5 steps.

An **unbounded** `do … end do` with an `exit` is also common, for example when reading input until the end of a file (Module 13). Use it only when the loop is guaranteed to end.

## 3.5 exit, cycle and named loops

`exit` leaves the innermost loop; `cycle` skips to its next iteration. With **names**, you can leave or continue an outer loop directly:

```fortran
program named_loops
    implicit none
    integer :: i, j, n_found

    ! Find the first pair (i, j) with i^2 + j^2 = 125 and i < j
    search: do i = 1, 20
        do j = i + 1, 20
            if (i**2 + j**2 == 125) then
                print '(a, i0, a, i0)', 'found ', i, '^2 + ', j
                exit search                 ! leaves BOTH loops
            end if
        end do
    end do search

    ! Count numbers in 1..30 that are not multiples of 2 or 3
    n_found = 0
    numbers: do i = 1, 30
        if (mod(i, 2) == 0) cycle numbers
        if (mod(i, 3) == 0) cycle numbers
        n_found = n_found + 1
    end do numbers
    print '(a, i0)', 'not divisible by 2 or 3: ', n_found
end program named_loops
```

Name the outer loop whenever you exit or cycle across more than one level; it documents intent and avoids the bug of leaving only the inner loop. `if` and `select case` constructs can be named too, which helps in long nested code.

:::exercise Collatz sequences
In a module `collatz`, write `collatz_steps(n)` returning the number of steps to reach 1 starting from `n ≥ 1` with the rule: if n is even, n ← n/2, otherwise n ← 3n + 1 (`collatz_steps(1)` is 0). Use `integer(int64)` for the running value, because sequences climb high. Then write `longest_below(limit)` returning the starting value below `limit` (i.e. in 1..limit−1) with the most steps (the smallest one in case of ties).

```fortran starter
module collatz
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
contains
    function collatz_steps(n) result(steps)
        integer, intent(in) :: n
        integer :: steps
        steps = n
    end function collatz_steps

    function longest_below(limit) result(best_start)
        integer, intent(in) :: limit
        integer :: best_start
        best_start = limit
    end function longest_below
end module collatz
```

```fortran solution
module collatz
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
contains
    function collatz_steps(n) result(steps)
        integer, intent(in) :: n
        integer :: steps
        integer(int64) :: x
        x = n
        steps = 0
        do while (x /= 1)
            if (mod(x, 2_int64) == 0) then
                x = x / 2
            else
                x = 3 * x + 1
            end if
            steps = steps + 1
        end do
    end function collatz_steps

    function longest_below(limit) result(best_start)
        integer, intent(in) :: limit
        integer :: best_start, n, s, best_steps
        best_start = 1
        best_steps = 0
        do n = 1, limit - 1
            s = collatz_steps(n)
            if (s > best_steps) then
                best_steps = s
                best_start = n
            end if
        end do
    end function longest_below
end module collatz
```

```fortran tests
program test_collatz
    use collatz
    use check_mod
    implicit none
    call check_eq('steps(1) = 0', collatz_steps(1), 0)
    call check_eq('steps(2) = 1', collatz_steps(2), 1)
    call check_eq('steps(6) = 8', collatz_steps(6), 8)
    call check_eq('steps(27) = 111', collatz_steps(27), 111)
    call check_eq('steps(837799) = 524', collatz_steps(837799), 524)
    call check_eq('longest below 10 starts at 9', longest_below(10), 9)
    call check_eq('longest below 1000 starts at 871', longest_below(1000), 871)
    call check_done()
end program test_collatz
```

**Line by line.** `x` is `int64` because, for example, starting at 837 799 the sequence climbs past 2.97×10⁹, beyond `huge(int32)`. `mod(x, 2_int64)` keeps both arguments the same kind (the standard requires it). `do while (x /= 1)` is fine here because every tested starting value is known to reach 1 (the Collatz conjecture is unproven in general, which is exactly why a production code would add an iteration limit). `longest_below` keeps the best so far and replaces it only on a strictly larger step count, so ties keep the smallest start.
:::

## 3.6 The block construct

`block … end block` opens a nested scope with its own declarations, in the middle of executable code. It keeps temporary variables close to where they're used and stops them from leaking into the rest of the program:

```fortran
program block_demo
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: data(6) = [2.0_dp, 4.0_dp, 4.0_dp, 4.0_dp, 5.0_dp, 7.0_dp]
    real(dp) :: mean, std_dev
    integer :: i

    mean = sum(data) / size(data)
    block
        real(dp) :: sum_sq          ! exists only inside this block
        sum_sq = 0.0_dp
        do i = 1, size(data)
            sum_sq = sum_sq + (data(i) - mean)**2
        end do
        std_dev = sqrt(sum_sq / (size(data) - 1))
    end block
    print '(a, f0.4, a, f0.4)', 'mean = ', mean, ', sample standard deviation = ', std_dev
end program block_demo
```

(`sum(data)` and `size(data)` are array intrinsics from Module 5.)

:::exercise Primes by trial division
In a module `primes`, write `is_prime(n)` (logical; `n ≤ 1` is not prime) testing divisors `d` only while `d*d ≤ n`, skipping even divisors after 2, and `count_primes(limit)` returning how many primes are ≤ `limit`. Use `exit` as soon as a divisor is found.

```fortran starter
module primes
    implicit none
contains
    function is_prime(n) result(p)
        integer, intent(in) :: n
        logical :: p
        p = mod(n, 2) == 1
    end function is_prime

    function count_primes(limit) result(c)
        integer, intent(in) :: limit
        integer :: c
        c = limit / 2
    end function count_primes
end module primes
```

```fortran solution
module primes
    implicit none
contains
    function is_prime(n) result(p)
        integer, intent(in) :: n
        logical :: p
        integer :: d
        if (n < 2) then
            p = .false.
            return
        end if
        if (n < 4) then
            p = .true.
            return
        end if
        if (mod(n, 2) == 0) then
            p = .false.
            return
        end if
        p = .true.
        d = 3
        do while (d * d <= n)
            if (mod(n, d) == 0) then
                p = .false.
                exit
            end if
            d = d + 2
        end do
    end function is_prime

    function count_primes(limit) result(c)
        integer, intent(in) :: limit
        integer :: c, n
        c = 0
        do n = 2, limit
            if (is_prime(n)) c = c + 1
        end do
    end function count_primes
end module primes
```

```fortran tests
program test_primes
    use primes
    use check_mod
    implicit none
    call check_eq('1 is not prime', is_prime(1), .false.)
    call check_eq('2 is prime', is_prime(2), .true.)
    call check_eq('9 is not prime', is_prime(9), .false.)
    call check_eq('97 is prime', is_prime(97), .true.)
    call check_eq('7919 (the 1000th prime)', is_prime(7919), .true.)
    call check_eq('7921 = 89^2 is not prime', is_prime(7921), .false.)
    call check_eq('primes <= 100', count_primes(100), 25)
    call check_eq('primes <= 10000', count_primes(10000), 1229)
    call check_done()
end program test_primes
```

**Line by line.** Small cases are dealt with first, each with `return` (which leaves the function immediately). After that, `n` is odd and at least 5, so only odd divisors are needed. A composite `n` always has a divisor no larger than √n, so the loop stops once `d*d > n`; testing `d*d <= n` avoids computing a square root and any rounding doubts. `exit` stops at the first divisor found. `7921 = 89²` checks that the loop includes `d*d == n`. Module 5 shows the much faster *sieve of Eratosthenes* using arrays.
:::

## 3.7 Fortran 2023: conditional expressions

Fortran 2023 adds a conditional *expression*, similar to C's `? :`, which also **guarantees** that only the selected operand is evaluated:

```fortran norun
y = ( x > 0.0_dp ? log(x) : 0.0_dp )           ! log is not evaluated when x <= 0
call solve(a, b, (present(tol) ? tol : 1.0e-8_dp))
```

Compiler support is arriving (check your compiler's release notes); until then, use an `if` statement or the `merge(tsource, fsource, mask)` intrinsic, which returns `tsource` where `mask` is true. Be aware that `merge` evaluates **both** arguments, so `merge(log(x), 0.0_dp, x > 0)` still computes `log(x)` for negative `x`.

:::quiz multi
Which loops are guaranteed to terminate?
- [x] `do i = 1, n` (with `n` a variable that the loop body modifies)
- [ ] `do while (abs(err) > tol)` for an iteration that may diverge
- [x] `do iter = 1, max_iter … if (converged) exit … end do`
- [ ] `do … end do` whose only `exit` is inside an `if` that may never be true
- [x] `do i = 10, 1` (positive step, start > end)
> A counted loop's trip count is fixed when it starts, even if `n` changes later, and a zero-trip loop ends immediately. Loops that only stop on a condition terminate only if the condition is eventually met.
:::

## Challenge questions

**1.** In `do i = 1, n; ...; n = n / 2; end do`, how many iterations run if `n` is 100 when the loop starts?

:::answer Answer
100. The iteration count is computed once, when the loop starts, from the values of `start`, `end` and `step` at that moment. Changing `n` inside the loop has no effect on the number of iterations (but changing it is confusing; don't do it). Changing `i` itself is not allowed at all.
:::

**2.** Why were real-valued `do` loop variables deleted from the language?

:::answer Answer
The trip count `(end − start + step)/step` is computed in floating point, so rounding can add or lose an iteration: `do x = 0.0, 1.0, 0.1` might run 10 or 11 times depending on how 0.1 and the division round on a given machine and compiler. Programs became non-portable in subtle ways. Use an integer counter and compute the real value from it (`x = x0 + i*dx`), which also avoids accumulating rounding error by repeated addition.
:::

**3.** An iterative solver is written as `do while (residual > tol)`. In production it sometimes hangs a cluster job for 48 hours. What two changes make it robust?

:::answer Answer
(1) Bound the loop: `do iter = 1, max_iter` with `if (residual <= tol) exit`, and after the loop check whether `iter > max_iter`; if so, report non-convergence (with `error stop`, a warning, or a status flag returned to the caller), so the job fails fast. (2) Make the test robust: use a relative tolerance (`residual <= tol * norm_of_rhs`), and also stop if `residual` becomes NaN (`ieee_is_nan`, Module 14) or grows by orders of magnitude, which signals divergence.
:::

## Module project: a logistic-map explorer

**Goal.** The logistic map `xₙ₊₁ = r xₙ (1 − xₙ)` is a famous model of population growth whose long-term behaviour changes with `r`: a single fixed point, then a cycle of period 2, 4, 8, … and then chaos. Write a program that, for `r` from 2.8 to 4.0 in steps of 0.02:

- iterates from `x₀ = 0.5`, discarding a transient of 2000 steps;
- detects the period `p` (1 to 64) of the cycle the orbit settles on, by checking whether `x` returns to within a tolerance after `p` steps;
- classifies the behaviour with `select case` (fixed point, period 2, period 4, …, chaos);
- prints a table, and finally the approximate `r` where each period first appears.

:::answer Full solution with line-by-line explanation
```fortran
module logistic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, settle, find_period

contains

    !> Iterate the map n times from x and return the final value.
    function settle(r, x0, n) result(x)
        real(dp), intent(in) :: r, x0
        integer, intent(in) :: n
        real(dp) :: x
        integer :: i
        x = x0
        do i = 1, n
            x = r * x * (1.0_dp - x)
        end do
    end function settle

    !> Smallest p in 1..max_period with x(n+p) ~ x(n), or 0 if none (chaos or very long cycle).
    function find_period(r, x_settled, max_period, tol) result(period)
        real(dp), intent(in) :: r, x_settled, tol
        integer, intent(in) :: max_period
        integer :: period
        real(dp) :: x
        integer :: p
        period = 0
        x = x_settled
        do p = 1, max_period
            x = r * x * (1.0_dp - x)
            if (abs(x - x_settled) < tol) then
                period = p
                exit
            end if
        end do
    end function find_period

end module logistic

program logistic_explorer
    use logistic
    implicit none
    integer, parameter :: n_transient = 5000, max_period = 64
    real(dp), parameter :: tol = 1.0e-9_dp, x0 = 0.3_dp
    real(dp) :: r, x
    integer :: k, period, last_period, n_no_cycle, target
    character(len=32) :: label

    print '(a)', '    r     period  behaviour'
    last_period = -1
    n_no_cycle = 0
    do k = 0, 59                                  ! r = 2.81, 2.83, ..., 3.99 (integer counter!)
        r = 2.81_dp + 0.02_dp * k
        x = settle(r, x0, n_transient)
        period = find_period(r, x, max_period, tol)

        select case (period)
        case (0)
            label = 'no short cycle: chaos'
            n_no_cycle = n_no_cycle + 1
        case (1)
            label = 'fixed point'
        case (2, 4, 8, 16, 32, 64)
            label = 'period-doubling cycle'
        case default
            label = 'periodic window'
        end select

        if (period /= last_period .or. k == 59) then    ! print where the behaviour changes, and the last r
            print '(f7.2, i8, 3x, a)', r, period, trim(label)
            last_period = period
        end if
    end do
    print '(/, i0, a)', n_no_cycle, ' of 60 values of r show no cycle of period <= 64'

    print '(/, a)', 'Fine scan: where does each period first appear?'
    k = 0
    do target = 2, 16
        if (iand(target, target - 1) /= 0) cycle      ! only powers of two: 2, 4, 8, 16
        do while (k <= 7000)
            r = 2.9_dp + 0.0001_dp * k
            x = settle(r, x0, 20000)
            period = find_period(r, x, max_period, 1.0e-7_dp)
            if (period == target) then
                print '(a, i2, a, f8.4)', '  period ', target, ' first seen near r = ', r
                exit
            end if
            k = k + 1
        end do
    end do
end program logistic_explorer
```

**The module** separates the mathematics from the reporting. `settle` runs the transient: after a few thousand iterations the orbit is on its attractor (except very close to a bifurcation, where convergence is slow, which is why the fine scan uses 20 000 steps). `find_period` iterates from the settled value and stops at the first `p` where the orbit returns within `tol`; it returns 0 if no period up to `max_period` is found.

**The scan** uses an integer `k` and computes `r = 2.81 + 0.02k`, the standard way to loop over real values: no accumulated rounding, and exactly 60 values. The grid deliberately avoids hitting a bifurcation point such as r = 3 exactly: there, convergence to the cycle is extremely slow and no period would be detected. The starting value is 0.3 rather than 0.5, because at r = 4 the orbit of 0.5 lands exactly on 1 and then on the fixed point 0. `select case` turns the period into a description, grouping powers of two (the period-doubling cascade) separately from other periods, such as the famous period-3 window near r ≈ 3.83.

**Printing only changes** keeps the table short and makes the structure visible: fixed point up to r = 3, period 2, period 4 from about 3.45, period 8 near 3.54, then chaos from about 3.57, interrupted by windows of order.

**The fine scan** searches for each power of two in turn (`iand(t, t−1) == 0` is a bit trick that is true exactly for powers of two) and continues from the `r` where the previous search stopped. It finds the periods first appearing at about 3.0, 3.449, 3.544 and 3.564. The gaps shrink by a factor that approaches **Feigenbaum's constant δ ≈ 4.669**, a universal number that appears in many systems on the route to chaos. (With a step of 0.0002 the estimates are rough; refine the scan near each bifurcation for more digits.)

**Extensions.** Estimate δ from the bifurcation points; compute the Lyapunov exponent `λ = lim (1/n) Σ ln|r(1 − 2xᵢ)|`, which is positive exactly in the chaotic regime; write `(r, x)` pairs for the last 200 iterations to a file and plot the bifurcation diagram.
:::
