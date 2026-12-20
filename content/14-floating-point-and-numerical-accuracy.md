---
title: Floating Point and Numerical Accuracy
part: Part III · I/O and Numerical Methods
focus: ★★★ Core
time: 9 h
summary: How IEEE 754 numbers are stored (sign, exponent, significand), spacing and machine epsilon, and the intrinsics that inspect them (epsilon, spacing, nearest, exponent, fraction); rounding error, absolute and relative error; catastrophic cancellation and how to rewrite formulas to avoid it; summation error and Kahan compensated summation; overflow, underflow and subnormals; infinities and NaN and the ieee_arithmetic module; floating-point exceptions and trapping; comparing reals safely; condition numbers and the difference between an ill-conditioned problem and an unstable algorithm. Project: an accuracy laboratory that measures the error of naive and stable algorithms against quadruple-precision references.
---

Every real number in a computer is an approximation, and every operation rounds. Usually the errors are tiny, but they can accumulate, be amplified by subtraction, or overflow into infinity and NaN. Knowing how floating point works lets you write formulas that stay accurate, recognise when a result can't be trusted, and choose precision deliberately. Module 2 introduced kinds and epsilon; this module goes deeper.

## 14.1 How a real is stored

An IEEE 754 binary floating-point number is **sign × significand × 2^exponent**, with the significand normalised to 1.xxx… in binary:

| Kind | Bits | Exponent bits | Significand bits | Decimal digits | Range |
|---|---|---|---|---|---|
| `real32` (single) | 32 | 8 | 23 (+1 hidden) | ~7 | 10⁻³⁸ to 10³⁸ |
| `real64` (double) | 64 | 11 | 52 (+1 hidden) | ~16 | 10⁻³⁰⁸ to 10³⁰⁸ |
| `real128` (quad) | 128 | 15 | 112 (+1 hidden) | ~34 | 10⁻⁴⁹³² to 10⁴⁹³² |

:::widget floatbits value=0.3
:::

Because the significand has a fixed number of bits, representable numbers are **evenly spaced within each power of two** and twice as far apart in the next one. The spacing next to 1 is **machine epsilon**, ε = 2⁻⁵² ≈ 2.2 × 10⁻¹⁶ for `real64`; the spacing near x is about ε|x|. Fortran lets you inspect all of this:

```fortran
program float_anatomy
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: x
    x = 1.0_dp
    print '(a, es24.16)', 'epsilon(1)       = ', epsilon(x)
    print '(a, es24.16)', 'spacing(1)       = ', spacing(x)
    print '(a, es24.16)', 'spacing(1e6)     = ', spacing(1.0e6_dp)
    print '(a, es24.16)', 'nearest(1, +1)   = ', nearest(x, 1.0_dp)
    print '(a, es24.16)', 'nearest(1, -1)   = ', nearest(x, -1.0_dp)    ! the gap below 1 is half the gap above
    print '(a, i0, a, f6.4)', 'exponent(10) = ', exponent(10.0_dp), ', fraction(10) = ', fraction(10.0_dp)
    print '(a, es11.3e3, a, es11.3e3)', 'huge = ', huge(x), ', tiny = ', tiny(x)
    print '(a, l1)', '0.1 + 0.2 == 0.3 ?  ', abs((0.1_dp + 0.2_dp) - 0.3_dp) < tiny(x)
    print '(a, es10.2)', '(0.1 + 0.2) - 0.3 = ', (0.1_dp + 0.2_dp) - 0.3_dp
end program float_anatomy
```

`exponent` and `fraction` use Fortran's model, x = fraction × 2^exponent with 0.5 ≤ fraction < 1, so 10 = 0.625 × 2⁴. And 0.1 + 0.2 ≠ 0.3 because none of the three decimal numbers is exactly representable in binary; each is rounded, and the roundings don't cancel.

## 14.2 Rounding error

IEEE arithmetic guarantees that each basic operation (+, −, ×, /, √) gives the **correctly rounded** exact result: fl(a ∘ b) = (a ∘ b)(1 + δ) with |δ| ≤ ε/2 (the **unit roundoff** u). A single operation is therefore accurate to about 16 digits in double precision. Trouble comes from **accumulation** over millions of operations and from **amplification** of earlier errors.

Two measures of error:

- absolute error |x̂ − x|;
- **relative error** |x̂ − x| / |x|, which measures correct digits: a relative error of 10⁻⁸ means about 8 correct significant digits. For floating point, relative error is the natural measure.

## 14.3 Catastrophic cancellation

Subtracting two nearly equal numbers loses the digits they share. The subtraction itself is exact, but it exposes the rounding errors already in its operands, which are now large *relative* to the small difference:

```fortran
program cancellation
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: x, naive, stable
    integer :: k
    print '(a)', '       x        (1 - cos x)/x^2 naive    2 sin^2(x/2)/x^2 stable'
    do k = 1, 8
        x = 10.0_dp**(-k)
        naive = (1.0_dp - cos(x)) / x**2
        stable = 2.0_dp * sin(x / 2.0_dp)**2 / x**2      ! the same function, rewritten
        print '(es10.1, 2es26.16)', x, naive, stable
    end do
    print '(a)', 'exact limit: 0.5'
end program cancellation
```

For x = 10⁻⁸, cos x rounds to exactly 1, so the naive formula returns 0 instead of 0.5: **every digit is lost**. The identity 1 − cos x = 2 sin²(x/2) involves no subtraction and stays accurate. Standard rewrites:

| Unstable | Stable |
|---|---|
| √(x+1) − √x | 1 / (√(x+1) + √x) |
| 1 − cos x | 2 sin²(x/2) |
| eˣ − 1 for small x | use a series, or `expm1` from C (Module 20) |
| log(1 + x) for small x | `log1p` from C, or a series |
| (−b + √(b² − 4ac)) / 2a when b > 0 | q = −(b + sign(b)√(b²−4ac))/2, roots q/a and c/q |
| Σx²/n − x̄² (variance) | Σ(x − x̄)²/n, or Welford's algorithm (Module 9) |

:::exercise A stable quadratic solver
Write a subroutine `quadratic_roots(a, b, c, x1, x2, n_real)` in a module `quadratic` for a ≠ 0 that returns the number of real roots (0, 1 or 2) and the roots in increasing order. Avoid cancellation: compute q = −(b + sign(√D, b))/2 with D = b² − 4ac, then the roots q/a and c/q. Handle D < 0 (no real roots; set x1 = x2 = 0), D = 0 (one double root, x1 = x2 = −b/2a), and the special case c = 0 (q/a and 0 still work only if q ≠ 0; when b = 0 too, both roots are 0).

```fortran starter
module quadratic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine quadratic_roots(a, b, c, x1, x2, n_real)
        real(dp), intent(in) :: a, b, c
        real(dp), intent(out) :: x1, x2
        integer, intent(out) :: n_real
        real(dp) :: d
        d = b**2 - 4 * a * c
        x1 = (-b - sqrt(abs(d))) / (2 * a)
        x2 = (-b + sqrt(abs(d))) / (2 * a)
        n_real = 2
    end subroutine quadratic_roots
end module quadratic
```

```fortran solution
module quadratic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine quadratic_roots(a, b, c, x1, x2, n_real)
        real(dp), intent(in) :: a, b, c
        real(dp), intent(out) :: x1, x2
        integer, intent(out) :: n_real
        real(dp) :: d, q, r1, r2
        x1 = 0.0_dp
        x2 = 0.0_dp
        d = b**2 - 4.0_dp * a * c
        if (d < 0.0_dp) then
            n_real = 0
        else if (.not. d > 0.0_dp) then                  ! d == 0: a double root
            n_real = 1
            x1 = -b / (2.0_dp * a)
            x2 = x1
        else
            n_real = 2
            q = -0.5_dp * (b + sign(sqrt(d), b))         ! b and sign(sqrt(d), b) never cancel
            r1 = q / a
            if (abs(q) > 0.0_dp) then
                r2 = c / q
            else
                r2 = 0.0_dp                              ! only when b = 0 and c = 0, so d = 0 above
            end if
            x1 = min(r1, r2)
            x2 = max(r1, r2)
        end if
    end subroutine quadratic_roots
end module quadratic
```

```fortran tests
program test_quadratic
    use quadratic
    use check_mod
    implicit none
    real(dp) :: x1, x2
    integer :: n
    call quadratic_roots(1.0_dp, -3.0_dp, 2.0_dp, x1, x2, n)
    call check_eq('two roots', n, 2)
    call check_close('roots 1 and 2', [x1, x2], [1.0_dp, 2.0_dp], 1.0e-14_dp)
    call quadratic_roots(1.0_dp, 1.0e8_dp, 1.0_dp, x1, x2, n)          ! naive formula loses the small root
    call check_close('tiny root -1e-8 (relative)', x2 / (-1.0e-8_dp), 1.0_dp, 1.0e-14_dp)
    call check_close('huge root -1e8 (relative)', x1 / (-1.0e8_dp), 1.0_dp, 1.0e-14_dp)
    call quadratic_roots(1.0_dp, 2.0_dp, 1.0_dp, x1, x2, n)
    call check_eq('double root count', n, 1)
    call check_close('double root -1', x1, -1.0_dp, 1.0e-15_dp)
    call quadratic_roots(1.0_dp, 0.0_dp, 1.0_dp, x1, x2, n)
    call check_eq('no real roots', n, 0)
    call quadratic_roots(2.0_dp, -4.0_dp, 0.0_dp, x1, x2, n)
    call check_close('c = 0 gives roots 0 and 2', [x1, x2], [0.0_dp, 2.0_dp], 1.0e-15_dp)
    call check_done()
end program test_quadratic
```

**Line by line.** For x² + 10⁸x + 1 the textbook formula computes the small root as (−10⁸ + √(10¹⁶ − 4))/2: the square root equals 10⁸ to 16 digits, so the subtraction leaves only noise, typically −7.45 × 10⁻⁹ instead of −1.0 × 10⁻⁸. `sign(sqrt(d), b)` gives √D the sign of b, so b + sign(√D, b) is a sum of two numbers with the same sign: no cancellation. That gives the large-magnitude root q/a accurately, and Vieta's formula x₁x₂ = c/a gives the other as c/q, again without subtraction. The tests compare *relative* errors, because both roots must be correct to almost all digits.
:::

## 14.4 Summation error and Kahan summation

Adding n numbers one by one accumulates up to (n − 1)u|Σ|xᵢ|| of error in the worst case: a small term added to a large running sum loses its low-order bits. **Kahan's compensated summation** keeps a running correction that recovers the lost bits, making the error essentially independent of n:

```fortran
module summation
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function kahan_sum(x)
        real(dp), intent(in) :: x(:)
        real(dp) :: s, c, y, t
        integer :: i
        s = 0.0_dp
        c = 0.0_dp                      ! the compensation: minus the low-order bits lost so far
        do i = 1, size(x)
            y = x(i) - c
            t = s + y                   ! low-order bits of y are lost here...
            c = (t - s) - y             ! ...and recovered here (algebraically zero!)
            s = t
        end do
        kahan_sum = s
    end function kahan_sum
end module summation

program summation_demo
    use, intrinsic :: iso_fortran_env, only: real128
    use summation
    implicit none
    integer, parameter :: n = 10000000
    real(dp), allocatable :: x(:)
    real(dp) :: naive
    real(real128) :: exact
    integer :: i

    allocate (x(n))
    x = 0.1_dp                                       ! 0.1 is not exactly representable
    naive = 0.0_dp
    do i = 1, n
        naive = naive + x(i)
    end do
    exact = real(x(1), real128) * n                  ! the exact sum of n copies of the stored value
    print '(a, es24.16)', 'exact (quad)     : ', real(exact, dp)
    print '(a, es24.16, a, es9.2)', 'naive loop       : ', naive, '  rel. error ', &
          real(abs((naive - exact) / exact), dp)
    print '(a, es24.16, a, es9.2)', 'intrinsic sum    : ', sum(x), '  rel. error ', &
          real(abs((sum(x) - exact) / exact), dp)
    print '(a, es24.16, a, es9.2)', 'Kahan            : ', kahan_sum(x), '  rel. error ', &
          real(abs((kahan_sum(x) - exact) / exact), dp)
end program summation_demo
```

Over 10⁷ additions the naive loop keeps only about 10 of its 16 digits (a relative error of about 10⁻¹⁰), while Kahan's result is correct to the last bit. Here, without optimisation, the intrinsic `sum` behaves exactly like the naive loop; with `-O2` and vectorisation, compilers keep several partial sums (one per SIMD lane), a mild form of **pairwise summation** that is usually somewhat more accurate. Note that aggressive optimisation flags such as `-ffast-math` allow the compiler to simplify `(t - s) - y` to zero, which silently turns Kahan back into naive summation. Never use `-ffast-math` on code that relies on exact IEEE semantics.

## 14.5 Overflow, underflow, infinity and NaN

- **Overflow**: a result larger than `huge` becomes **+Infinity** (or −Infinity).
- **Underflow**: results smaller than `tiny` become **subnormal** numbers (gradually losing precision) and eventually 0.
- Invalid operations, 0/0, ∞ − ∞, √(−1), produce **NaN** (Not a Number). NaN propagates through every later operation, and **every comparison with NaN is false**, including NaN == NaN.

The intrinsic module `ieee_arithmetic` detects and creates these values portably:

```fortran warn
program ieee_values
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, &
                                              ieee_is_nan, ieee_is_finite, ieee_is_normal
    implicit none
    real(dp) :: nan, inf, big, sub
    nan = ieee_value(nan, ieee_quiet_nan)
    inf = ieee_value(inf, ieee_positive_inf)
    big = huge(1.0_dp)
    sub = tiny(1.0_dp) / 1024.0_dp                       ! a subnormal number
    print '(a, l1, a, l1)', 'nan == nan: ', nan == nan, ',  ieee_is_nan(nan): ', ieee_is_nan(nan)
    print '(a, l1)', 'nan > 0 or nan <= 0: ', nan > 0.0_dp .or. nan <= 0.0_dp
    print '(a, es10.3, a, l1)', 'inf - huge = ', inf - big, ', finite? ', ieee_is_finite(inf - big)
    print '(a, es11.3e3, a, l1)', 'subnormal: ', sub, ', normal? ', ieee_is_normal(sub)
    print '(a, es10.3)', 'huge * 2 (overflow): ', big * 2.0_dp
    print '(a, l1)', 'is 1/inf zero? ', abs(1.0_dp / inf) < tiny(1.0_dp)
end program ieee_values
```

(gfortran warns about the comparisons involving NaN, which are precisely the point of the demonstration.)

`x /= x` is the classic NaN test, but compilers may optimise it away; use `ieee_is_nan(x)`.

### Trapping

By default, an invalid operation silently produces NaN, which can travel through a long run and poison the output. During development it's better to **stop at the first bad operation**. gfortran's `-ffpe-trap=invalid,zero,overflow` does that: the program dies with SIGFPE and a backtrace pointing at the offending line. In this course, the **🛡 FP traps** toggle on every runnable example adds exactly that flag. Try it on this program:

```fortran
program find_the_nan
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: v(5), w(5)
    integer :: i
    v = [4.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, 9.0_dp]
    do i = 1, 5
        w(i) = sqrt(v(i)) / v(i)          ! sqrt(-1) and 0/0: NaN
    end do
    print '(5es11.3)', w                  ! without traps: NaN appears in the output, origin unknown
end program find_the_nan
```

Without traps, two `NaN`s appear in the output. With the **🛡 FP traps** box ticked, the program stops at line 8, at the first invalid operation, with "Floating-point exception - erroneous arithmetic operation". The standard way to do this inside the program is `ieee_set_halting_mode` from `ieee_exceptions`, or you can test flags with `ieee_get_flag` after a computation.

```fortran exit trap
program trapped
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: x, y
    x = 0.0_dp
    y = 1.0_dp / x                        ! division by zero: with -ffpe-trap this stops here
    print *, y
end program trapped
```

## 14.6 Comparing reals

Never compare computed reals with `==`; ask whether they're **close enough**. The robust test combines a relative and an absolute tolerance:

|a − b| ≤ max(rtol · max(|a|, |b|), atol)

The relative part handles large values; the absolute part handles values near zero, where relative error is meaningless. Choose `rtol` from the accuracy you expect (e.g. 10⁻¹² for a stable double computation, 10⁻⁶ for an iterative solver) and `atol` from the scale of the problem. Comparing integers, or reals that hold small integers and were never rounded, with `==` is fine.

:::exercise Approximately equal, in ULPs and tolerances
In a module `fpcompare`, write:

- `is_close(a, b, rtol, atol)`: the combined test above, returning `.false.` if either argument is NaN (use `ieee_is_nan`);
- `ulps_between(a, b)`: the number of representable doubles from a to b (both finite, same sign). Map each to an integer with `transfer(x, 0_int64)`, which, for positive doubles, increases monotonically with the value; return the absolute difference. For negative numbers of the same sign the same works with the magnitudes.

```fortran starter
module fpcompare
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    implicit none
contains
    pure logical function is_close(a, b, rtol, atol)
        real(dp), intent(in) :: a, b, rtol, atol
        is_close = abs(a - b) < rtol + atol
    end function is_close

    pure integer(int64) function ulps_between(a, b)
        real(dp), intent(in) :: a, b
        ulps_between = int(abs(a - b), int64)
    end function ulps_between
end module fpcompare
```

```fortran solution
module fpcompare
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    implicit none
contains
    pure logical function is_close(a, b, rtol, atol)
        real(dp), intent(in) :: a, b, rtol, atol
        if (ieee_is_nan(a) .or. ieee_is_nan(b)) then
            is_close = .false.
        else
            is_close = abs(a - b) <= max(rtol * max(abs(a), abs(b)), atol)
        end if
    end function is_close

    pure integer(int64) function ulps_between(a, b)
        real(dp), intent(in) :: a, b
        ulps_between = abs(transfer(abs(a), 0_int64) - transfer(abs(b), 0_int64))
    end function ulps_between
end module fpcompare
```

```fortran tests
program test_fpcompare
    use fpcompare
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use check_mod
    implicit none
    real(dp) :: nan
    nan = ieee_value(nan, ieee_quiet_nan)
    call check('0.1 + 0.2 is close to 0.3', is_close(0.1_dp + 0.2_dp, 0.3_dp, 1.0e-12_dp, 0.0_dp))
    call check('1e6 and 1e6+1 differ at rtol 1e-9', .not. is_close(1.0e6_dp, 1.0e6_dp + 1, 1.0e-9_dp, 0.0_dp))
    call check('tiny values close with atol', is_close(1.0e-20_dp, -1.0e-20_dp, 1.0e-12_dp, 1.0e-15_dp))
    call check('NaN is never close', .not. is_close(nan, nan, 1.0_dp, 1.0_dp))
    call check_eq('next double after 1 is 1 ulp away', ulps_between(1.0_dp, nearest(1.0_dp, 2.0_dp)), 1_int64)
    call check_eq('0.1+0.2 vs 0.3: 1 ulp', ulps_between(0.1_dp + 0.2_dp, 0.3_dp), 1_int64)
    call check_eq('1 and 2 are 2^52 ulps apart', ulps_between(1.0_dp, 2.0_dp), 2_int64**52)
    call check_eq('negative pair', ulps_between(-1.0_dp, nearest(-1.0_dp, -2.0_dp)), 1_int64)
    call check_done()
end program test_fpcompare
```

**Line by line.** `is_close` uses `<=` so that exactly equal values pass even with zero tolerances; the NaN check comes first because every comparison with NaN is false, which would make `abs(a - b) <= …` false anyway, but stating it makes the intent explicit. IEEE doubles have a useful property: for non-negative values, the bit patterns read as integers are ordered like the values themselves, and consecutive doubles have consecutive bit patterns. So `transfer(x, 0_int64)` turns "how many doubles lie between" into integer subtraction. A difference of 1 ulp (unit in the last place) is the smallest possible; 0.1 + 0.2 lands exactly one double above 0.3. Between 1 and 2 there are 2⁵² doubles, the number of significand bits.
:::

## 14.7 Conditioning and stability

Two different things can make a computed result wrong:

- An **ill-conditioned problem**: the exact answer is very sensitive to its inputs. The **condition number** κ measures how much relative input errors are amplified: relative output error ≲ κ × relative input error. Since inputs carry at least rounding error u, expect to lose about log₁₀ κ digits whatever algorithm you use. Example: solving A x = b with a nearly singular A (κ(A) large; Module 15).
- An **unstable algorithm**: the problem is well conditioned, but the algorithm amplifies rounding errors, like the naive quadratic formula or 1 − cos x above. The cure is a better algorithm.

A **backward stable** algorithm gives the exact answer to a slightly perturbed problem; combined with the condition number this gives a reliable error estimate: error ≈ κ · u. Most of numerical analysis is about finding backward stable algorithms and estimating κ.

:::quiz multi
Which statements about floating-point arithmetic are true?
- [x] `(a + b) + c` and `a + (b + c)` can give different results
- [ ] Using `real128` makes an ill-conditioned problem well conditioned
- [x] NaN compares false with every value, including itself
- [x] Subtracting two nearly equal numbers is exact, but exposes earlier rounding errors
- [ ] `-ffast-math` is always safe because it only reorders operations
> Higher precision reduces the input errors that κ amplifies, so it helps, but κ itself is a property of the problem. Floating-point addition isn't associative, which is exactly what `-ffast-math` ignores when it reorders operations.
:::

## Challenge questions

**1.** A code computes the energy of a molecule as E = E_total − E_reference, where both are about −10⁵ hartree and the difference is about 10⁻³ hartree. How many significant digits can the difference have in double precision, and what follows for the accuracy required of E_total?

:::answer Answer
Each energy carries a relative rounding error of at least u ≈ 1.1 × 10⁻¹⁶, i.e. an absolute error of about 10⁻¹¹ hartree for a value of 10⁵. The difference of 10⁻³ therefore has a relative error of at least 10⁻⁸: about 8 significant digits, half of those available. In practice the energies come from iterative calculations converged to some tolerance, and that tolerance, not rounding, usually dominates: to get the difference to 3 digits (10⁻⁶ hartree), each total energy must be converged to better than about 10⁻⁶ hartree absolute, i.e. a relative 10⁻¹¹. Cancellation in differences is why convergence thresholds in electronic-structure codes are so tight.
:::

**2.** Why can the result of `sum(x)` change when the same program is compiled with different optimisation flags or run with a different number of threads?

:::answer Answer
Floating-point addition isn't associative, so the result depends on the order of the additions. Vectorisation splits a sum into several partial sums (one per SIMD lane) that are combined at the end; parallel reductions (OpenMP, MPI) combine per-thread partial sums in an order that depends on the number of threads. Each order gives a slightly different rounding. The differences are at the level of the summation error bound, but they break bit-for-bit reproducibility. Reproducible reductions need a fixed order or compensated/exact summation.
:::

**3.** The series Σ 1/k² converges to π²/6. Summing k = 1 to 10⁸ forwards in single precision gives 1.644725 (only 4 correct digits), while summing backwards gives 1.644934. Why?

:::answer Answer
Forwards, the running sum quickly approaches 1.64, and from then on each new term 1/k² is added to a number whose spacing in single precision is about 1.2 × 10⁻⁷. Once 1/k² falls below half that spacing (k ≳ 4000), adding it doesn't change the sum at all, so all the remaining terms are lost, and they add up to about 1/4000 ≈ 2.5 × 10⁻⁴, the observed error. Backwards, the small terms are added together first while the sum is still small, so they accumulate accurately before the large terms arrive. Adding numbers from smallest to largest magnitude reduces summation error; Kahan summation removes most of it regardless of order.
:::

## Module project: an accuracy laboratory

**Goal.** Use `real128` (quadruple precision, about 34 digits) as a reference to measure the **relative error** of double-precision algorithms, naive and stable, on five classic problems:

1. summing the harmonic series Σ1/k, forwards, backwards, pairwise and with Kahan;
2. the variance of data with a large mean, by the one-pass textbook formula, the two-pass formula and Welford;
3. log Σ exp(xᵢ) (the log-sum-exp of statistical mechanics and machine learning) for large xᵢ, naive and with the max shift;
4. eˣ − 1 for small x, naive and with a stable rewrite;
5. a finite-difference derivative as a function of step size h, showing the trade-off between truncation and rounding error.

:::answer Full solution with line-by-line explanation
```fortran
module accuracy_lab
    use, intrinsic :: iso_fortran_env, only: dp => real64, qp => real128
    implicit none
contains
    pure real(dp) function rel_err(approx, exact)
        real(dp), intent(in) :: approx
        real(qp), intent(in) :: exact
        rel_err = real(abs((real(approx, qp) - exact) / exact), dp)
    end function rel_err

    pure recursive real(dp) function pairwise_sum(x) result(s)
        real(dp), intent(in) :: x(:)
        integer :: m
        if (size(x) <= 8) then
            s = sum(x)
        else
            m = size(x) / 2
            s = pairwise_sum(x(:m)) + pairwise_sum(x(m + 1:))
        end if
    end function pairwise_sum

    pure real(dp) function kahan(x)
        real(dp), intent(in) :: x(:)
        real(dp) :: c, y, t
        integer :: i
        kahan = 0.0_dp
        c = 0.0_dp
        do i = 1, size(x)
            y = x(i) - c
            t = kahan + y
            c = (t - kahan) - y
            kahan = t
        end do
    end function kahan

    pure real(dp) function expm1_stable(x)               ! e^x - 1 without cancellation
        real(dp), intent(in) :: x
        real(dp) :: u
        u = exp(x)
        if (abs(x) < 1.0e-5_dp) then
            expm1_stable = x * (1.0_dp + x * (0.5_dp + x / 6.0_dp))   ! Taylor series, enough terms here
        else if (abs(u - 1.0_dp) > 0.0_dp) then
            expm1_stable = (u - 1.0_dp) * x / log(u)  ! Kahan's trick: errors in u cancel
        else
            expm1_stable = x
        end if
    end function expm1_stable
end module accuracy_lab

program accuracy_laboratory
    use accuracy_lab
    implicit none
    integer, parameter :: n = 1000000
    real(dp), allocatable :: terms(:), data(:), xs(:)
    real(qp) :: ref
    real(dp) :: s, mean, m2, delta, var1, var2, var3, sum_x, sum_x2, xmax, h, d
    integer :: k, i

    ! ---------------------------------------------------------------- 1. harmonic sum
    allocate (terms(n))
    terms = [(1.0_dp / k, k = 1, n)]
    ref = 0.0_qp
    do k = n, 1, -1
        ref = ref + real(terms(k), qp)                   ! exact sum of the stored terms, in quad
    end do
    print '(a, i0, a)', '1. harmonic sum of ', n, ' terms, relative errors:'
    s = 0.0_dp
    do k = 1, n
        s = s + terms(k)
    end do
    print '(a, es9.2)', '   forwards       ', rel_err(s, ref)
    s = 0.0_dp
    do k = n, 1, -1
        s = s + terms(k)
    end do
    print '(a, es9.2)', '   backwards      ', rel_err(s, ref)
    print '(a, es9.2)', '   pairwise       ', rel_err(pairwise_sum(terms), ref)
    print '(a, es9.2)', '   Kahan          ', rel_err(kahan(terms), ref)

    ! ---------------------------------------------------------------- 2. variance, large mean
    allocate (data(1000))
    data = [(1.0e9_dp + real(mod(i * 7919, 1000), dp) / 1000.0_dp, i = 1, 1000)]
    ref = 0.0_qp
    block
        real(qp) :: qmean
        qmean = sum(real(data, qp)) / 1000
        ref = sum((real(data, qp) - qmean)**2) / 999
    end block
    sum_x = sum(data)
    sum_x2 = sum(data**2)
    var1 = (sum_x2 - sum_x**2 / 1000) / 999              ! textbook one-pass formula
    var2 = sum((data - sum_x / 1000)**2) / 999            ! two-pass formula
    mean = 0.0_dp
    m2 = 0.0_dp
    do i = 1, 1000                                        ! Welford
        delta = data(i) - mean
        mean = mean + delta / i
        m2 = m2 + delta * (data(i) - mean)
    end do
    var3 = m2 / 999
    print '(/, a)', '2. variance of 1000 values near 1e9 (exact ~0.0834):'
    print '(a, es12.4, a, es9.2)', '   one-pass      ', var1, '   rel. error ', rel_err(var1, ref)
    print '(a, es12.4, a, es9.2)', '   two-pass      ', var2, '   rel. error ', rel_err(var2, ref)
    print '(a, es12.4, a, es9.2)', '   Welford       ', var3, '   rel. error ', rel_err(var3, ref)

    ! ---------------------------------------------------------------- 3. log-sum-exp
    xs = [800.0_dp, 801.0_dp, 799.5_dp]
    ref = log(sum(exp(real(xs, qp))))                    ! quad has the range for e^800
    xmax = maxval(xs)
    print '(/, a)', '3. log(sum(exp(x))) for x = 800, 801, 799.5:'
    print '(a, es12.4, a)', '   naive         ', log(sum(exp(xs))), '   (exp(800) overflows to Infinity)'
    s = xmax + log(sum(exp(xs - xmax)))
    print '(a, f12.8, a, es9.2)', '   shifted       ', s, '   rel. error ', rel_err(s, ref)

    ! ---------------------------------------------------------------- 4. exp(x) - 1
    print '(/, a)', '4. exp(x) - 1, relative errors:'
    print '(a)', '         x        naive       stable'
    do k = 3, 15, 3
        h = 10.0_dp**(-k)
        ref = exp(real(h, qp)) - 1.0_qp
        print '(es10.1, 2es12.2)', h, rel_err(exp(h) - 1.0_dp, ref), rel_err(expm1_stable(h), ref)
    end do

    ! ---------------------------------------------------------------- 5. finite differences
    print '(/, a)', '5. forward difference of sin at x = 1: error vs step h'
    print '(a)', '        h       error     (truncation ~ h/2 sin 1, rounding ~ 2u/h)'
    do k = 1, 15, 2
        h = 10.0_dp**(-k)
        d = (sin(1.0_dp + h) - sin(1.0_dp)) / h
        print '(es10.1, es11.2)', h, rel_err(d, cos(1.0_qp))
    end do
end program accuracy_laboratory
```

**The reference.** `real128` has about 34 significant digits, so a quad computation of the same quantity is "exact" for the purpose of measuring double-precision errors. `rel_err` converts the double result to quad before subtracting, so the measurement itself adds no error. (Quad arithmetic is done in software, typically 10 to 100 times slower than double, so it's a tool for checking, not for production.)

**1. Summation.** With a million terms, the forward sum has a relative error of about 5 × 10⁻¹⁴, and the backward sum (small terms first) is about 15 times better. Pairwise summation splits the array recursively, so its error bound grows like log n instead of n; here it and Kahan's sum are both correct to the last bit (relative error below u ≈ 1.1 × 10⁻¹⁶).

**2. Variance.** The data have mean 10⁹ and variance about 0.08. The one-pass formula subtracts two numbers of about 10²¹ that agree in all but their last few digits, and the result is garbage: 131 instead of 0.083, a relative error of over 1000 (it can just as well come out negative). The two-pass formula subtracts the accurately computed mean *before* squaring and gets 13 correct digits. Welford's algorithm also avoids the catastrophe and keeps about 7 digits; its running mean is updated a thousand times with small increments, each rounded relative to 10⁹, and those errors leak into the deviations. When the data fit in memory, two passes are best; Welford's single pass is the choice for streaming data.

**3. Log-sum-exp.** e⁸⁰⁰ overflows double precision, so the naive formula gives Infinity. Factoring out the maximum, log Σ e^xᵢ = m + log Σ e^(xᵢ−m), keeps every exponential ≤ 1 and gives the result to full precision. The same trick appears in partition functions, softmax and Boltzmann weights.

**4. eˣ − 1.** For small x, eˣ rounds to a number close to 1 and the subtraction keeps only the rounding noise: at x = 10⁻¹⁵ the naive result is wrong by about 10%. The stable version uses a Taylor series for very small x and Kahan's trick (u − 1)·x/log(u) otherwise, in which the rounding errors of u in numerator and denominator cancel. Production code should call the C library's `expm1` (Module 20).

**5. Finite differences.** The forward difference has a truncation error ~ (h/2)|f''| that shrinks with h, and a rounding error ~ 2u|f|/h that grows as h shrinks. The total is smallest at h ≈ √u ≈ 10⁻⁸, where the error is about 10⁻⁸; smaller steps make the result *worse*, and at h = 10⁻¹⁵ it's off by a few per cent. This trade-off is why Module 4's Richardson extrapolation and central differences matter, and why automatic differentiation is used when accurate derivatives are needed.

**Extensions.** Add the condition number of each problem and compare error with κ·u; implement the dot product with compensated arithmetic (`dot2` of Ogita, Rump and Oishi); rerun everything in single precision and compare.
:::
