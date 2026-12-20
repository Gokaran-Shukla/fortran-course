---
title: Roots, Optimisation, Interpolation and FFT
part: Part III · I/O and Numerical Methods
focus: ★★☆ Important
time: 9 h
summary: Solving f(x) = 0 by bisection, Newton and the secant method, their convergence rates, and a safeguarded hybrid that never fails; Newton's method for systems; minimisation in one dimension (golden section) and many (gradient descent with line search); linear least-squares fitting; polynomial interpolation and the Runge phenomenon, piecewise and cubic-spline interpolation; sorting large arrays (merge sort, index sorting) and binary search; the discrete Fourier transform and the radix-2 fast Fourier transform, spectra, aliasing and Parseval's theorem. Project: a spectrum analyser that finds the frequencies, amplitudes and damping of a noisy signal with the FFT, peak interpolation and a least-squares fit.
---

This module collects the remaining numerical tools that appear in nearly every scientific code: finding where a function vanishes, finding where it's smallest, filling in between data points, sorting, and moving between time and frequency. Each is a small amount of code with a lot of theory behind it; the aim is to understand the convergence behaviour and failure modes well enough to choose and trust a method.

## 17.1 Root finding

| Method | Needs | Convergence | Can fail? |
|---|---|---|---|
| Bisection | a bracket [a, b] with a sign change | linear: 1 bit per step | no (if f is continuous) |
| Newton | f and f′, a good start | quadratic: digits double each step | yes: diverges or cycles from a bad start |
| Secant | two starting points | superlinear (order 1.618) | yes |
| Brent / safeguarded Newton | a bracket | superlinear | no |

**Quadratic convergence** means the error eₖ₊₁ ≈ C eₖ²: once Newton is close, 10⁻² becomes 10⁻⁴, 10⁻⁸, 10⁻¹⁶ in three steps. Far from the root it may do anything. Production codes therefore combine a fast method with bisection's guarantee:

```fortran
module roots
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    abstract interface
        pure real(dp) function func(x)
            import :: dp
            real(dp), intent(in) :: x
        end function func
    end interface
contains
    real(dp) function bisect(f, a_in, b_in, tol, iters)
        procedure(func) :: f
        real(dp), intent(in) :: a_in, b_in, tol
        integer, intent(out) :: iters
        real(dp) :: a, b, m
        a = a_in
        b = b_in
        iters = 0
        do while (b - a > tol)
            m = 0.5_dp * (a + b)
            if ((f(m) > 0.0_dp) .eqv. (f(a) > 0.0_dp)) then      ! same sign as at a
                a = m
            else
                b = m
            end if
            iters = iters + 1
        end do
        bisect = 0.5_dp * (a + b)
    end function bisect

    real(dp) function newton(f, df, x0, tol, iters)
        procedure(func) :: f, df
        real(dp), intent(in) :: x0, tol
        integer, intent(out) :: iters
        real(dp) :: dx
        newton = x0
        do iters = 1, 50
            dx = f(newton) / df(newton)
            newton = newton - dx
            if (abs(dx) < tol) return
        end do
    end function newton

    pure real(dp) function g(x)
        real(dp), intent(in) :: x
        g = cos(x) - x
    end function g
    pure real(dp) function dg(x)
        real(dp), intent(in) :: x
        dg = -sin(x) - 1.0_dp
    end function dg
end module roots

program root_finding
    use roots
    implicit none
    integer :: n
    real(dp) :: r
    r = bisect(g, 0.0_dp, 1.0_dp, 1.0e-14_dp, n)
    print '(a, f20.16, a, i0, a)', 'bisection: ', r, '  (', n, ' iterations)'
    r = newton(g, dg, 1.0_dp, 1.0e-14_dp, n)
    print '(a, f20.16, a, i0, a)', 'Newton:    ', r, '  (', n, ' iterations)'
end program root_finding
```

Both find the fixed point of the cosine, 0.7390851332151607. Bisection needs 47 halvings to reach 10⁻¹⁴; Newton needs 5 iterations. (The sign test compares two logicals with `.eqv.`, which avoids both the overflow risk of testing f(m)·f(a) > 0 and gfortran's warning about comparing reals with `==`.)

:::exercise A safeguarded Newton solver
Write `real(dp) function safe_newton(f, df, a, b, tol)` in a module `safe_roots` for a function with f(a) and f(b) of opposite signs. Keep a bracket [lo, hi] that always contains a sign change, start at its midpoint, and at each step:

- compute the Newton step x − f(x)/f′(x);
- if it lands outside the bracket (or f′ = 0), take the bisection step (lo + hi)/2 instead;
- update the bracket using the sign of f at the new point;
- stop when the step is smaller than `tol` or f is exactly 0.

It must converge for f(x) = x³ − 2x + 2 on [−3, 0], where plain Newton from x = 0 cycles forever between 0 and 1.

```fortran starter
module safe_roots
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    abstract interface
        pure real(dp) function func(x)
            import :: dp
            real(dp), intent(in) :: x
        end function func
    end interface
contains
    real(dp) function safe_newton(f, df, a, b, tol)
        procedure(func) :: f, df
        real(dp), intent(in) :: a, b, tol
        safe_newton = 0.5_dp * (a + b) - f(a) * df(b) * tol
    end function safe_newton
end module safe_roots
```

```fortran solution
module safe_roots
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    abstract interface
        pure real(dp) function func(x)
            import :: dp
            real(dp), intent(in) :: x
        end function func
    end interface
contains
    real(dp) function safe_newton(f, df, a, b, tol) result(x)
        procedure(func) :: f, df
        real(dp), intent(in) :: a, b, tol
        real(dp) :: lo, hi, fx, dfx, x_new
        integer :: it
        lo = min(a, b)
        hi = max(a, b)
        if (f(lo) > 0.0_dp) then                    ! orient so that f(lo) < 0 < f(hi)
            x = lo
            lo = hi
            hi = x
        end if
        x = 0.5_dp * (lo + hi)
        do it = 1, 200
            fx = f(x)
            if (.not. abs(fx) > 0.0_dp) return      ! exact root
            if (fx < 0.0_dp) then
                lo = x
            else
                hi = x
            end if
            dfx = df(x)
            x_new = 0.5_dp * (lo + hi)              ! default: bisection
            if (abs(dfx) > 0.0_dp) then
                if ((x - fx / dfx - lo) * (x - fx / dfx - hi) < 0.0_dp) x_new = x - fx / dfx
            end if
            if (abs(x_new - x) < tol) then
                x = x_new
                return
            end if
            x = x_new
        end do
    end function safe_newton
end module safe_roots

module cubic_test
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function p(x)
        real(dp), intent(in) :: x
        p = x**3 - 2.0_dp * x + 2.0_dp
    end function p
    pure real(dp) function dp_(x)
        real(dp), intent(in) :: x
        dp_ = 3.0_dp * x**2 - 2.0_dp
    end function dp_
    pure real(dp) function q(x)
        real(dp), intent(in) :: x
        q = atan(x - 1.0_dp)                        ! plain Newton diverges from far away
    end function q
    pure real(dp) function dq(x)
        real(dp), intent(in) :: x
        dq = 1.0_dp / (1.0_dp + (x - 1.0_dp)**2)
    end function dq
end module cubic_test
```

```fortran tests
program test_safe_newton
    use safe_roots
    use cubic_test
    use check_mod
    implicit none
    real(dp) :: r
    r = safe_newton(p, dp_, -3.0_dp, 0.0_dp, 1.0e-13_dp)
    call check_close('root of x^3 - 2x + 2', r, -1.7692923542386314_dp, 1.0e-12_dp)
    call check_close('residual is tiny', p(r), 0.0_dp, 1.0e-11_dp)
    r = safe_newton(q, dq, -20.0_dp, 30.0_dp, 1.0e-13_dp)
    call check_close('root of atan(x - 1) from a wide bracket', r, 1.0_dp, 1.0e-12_dp)
    r = safe_newton(p, dp_, 0.0_dp, -3.0_dp, 1.0e-13_dp)
    call check_close('bracket given in reverse order', r, -1.7692923542386314_dp, 1.0e-12_dp)
    call check_done()
end program test_safe_newton
```

**Line by line.** The bracket is oriented once so that f(lo) < 0 < f(hi); after each evaluation the new point replaces whichever end has the same sign, so the root always stays inside. The Newton step is accepted only if it falls strictly inside the bracket, which the product test (x_N − lo)(x_N − hi) < 0 checks in one line. Otherwise bisection halves the bracket, so the method can never do worse than bisection, and near the root, where Newton's steps stay inside, it converges quadratically. Newton alone on arctan(x − 1) from far away overshoots further each step; here the bracket catches it.
:::

**Newton's method for systems** F(x) = 0 replaces the division by f′ with a linear solve: J(xₖ) Δx = −F(xₖ), xₖ₊₁ = xₖ + Δx, where J is the Jacobian matrix ∂Fᵢ/∂xⱼ. Each iteration costs one LU factorisation (Module 15). It's the engine of implicit time stepping, self-consistent field iterations and nonlinear finite elements.

## 17.2 Optimisation

- **One dimension, no derivatives**: the **golden-section search** shrinks a bracket [a, b] containing a minimum by the factor 0.618 per step, reusing one function value each time. It's the minimisation analogue of bisection.
- **Many dimensions**: **gradient descent** steps along −∇f; with a **line search** along that direction it always decreases f but zig-zags in long narrow valleys. **Conjugate gradients** (nonlinear CG) and **quasi-Newton** methods (BFGS, L-BFGS) build curvature information from successive gradients and converge far faster. **Newton's method** for minimisation solves H Δx = −∇f with the Hessian H.
- **No derivatives in many dimensions**: Nelder–Mead simplex search. Robust but slow beyond about 10 variables.
- **Global optimisation** (many local minima: protein folding, crystal structure prediction): simulated annealing, genetic algorithms, basin hopping; Module 18's Monte Carlo methods are the basis of several of these.

```fortran
module golden
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function lj(r)                       ! Lennard-Jones potential, epsilon = sigma = 1
        real(dp), intent(in) :: r
        lj = 4.0_dp * (r**(-12) - r**(-6))
    end function lj

    real(dp) function golden_min(a_in, b_in, tol)
        real(dp), intent(in) :: a_in, b_in, tol
        real(dp), parameter :: phi = (sqrt(5.0_dp) - 1.0_dp) / 2.0_dp     ! 0.618...
        real(dp) :: a, b, c, d, fc, fd
        integer :: n
        a = a_in
        b = b_in
        c = b - phi * (b - a)
        d = a + phi * (b - a)
        fc = lj(c)
        fd = lj(d)
        n = 0
        do while (b - a > tol)
            if (fc < fd) then                 ! the minimum is in [a, d]
                b = d
                d = c
                fd = fc
                c = b - phi * (b - a)
                fc = lj(c)
            else                              ! the minimum is in [c, b]
                a = c
                c = d
                fc = fd
                d = a + phi * (b - a)
                fd = lj(d)
            end if
            n = n + 1
        end do
        golden_min = 0.5_dp * (a + b)
        print '(a, i0, a)', 'golden section: ', n, ' iterations'
    end function golden_min
end module golden

program minimise
    use golden
    implicit none
    real(dp) :: rmin
    rmin = golden_min(0.9_dp, 2.0_dp, 1.0e-8_dp)
    print '(a, f14.10, a, f14.10)', 'minimum at r = ', rmin, ',  exact 2^(1/6) = ', 2.0_dp**(1.0_dp / 6.0_dp)
    print '(a, f14.10)', 'V(rmin) = ', lj(rmin)
end program minimise
```

Notice the tolerance: 10⁻⁸, not 10⁻¹⁴. Near a minimum f(x) ≈ f(x*) + ½f″(x*)(x − x*)², so a change in x of δ changes f only by ~δ². Function values can't distinguish points closer than about √ε ≈ 10⁻⁸ apart, and asking for more is meaningless. Minima can only be located to about half the digits of the function values.

## 17.3 Least-squares fitting

Fitting a model with parameters c to data (xᵢ, yᵢ) by minimising Σ(yᵢ − model(xᵢ; c))² is the most common optimisation problem in science. If the model is **linear in the parameters** (polynomials, sums of known functions), the minimum solves a linear system. With the design matrix Aᵢⱼ = φⱼ(xᵢ):

- **normal equations**: (AᵀA) c = Aᵀy. Simple, but κ(AᵀA) = κ(A)², so it loses twice as many digits;
- **QR factorisation** or the **SVD** of A: stable, and the standard in LAPACK (`dgels`, `dgelsd`).

Nonlinear models (exponential decays with unknown rates, Lorentzian peaks) need iterative methods: **Gauss–Newton** and **Levenberg–Marquardt**, which linearise the model around the current parameters at each step. Often a nonlinear model can be **linearised exactly**: y = A e^(−γt) becomes log y = log A − γt, a straight-line fit (with the caveat that the transformation changes how errors are weighted). The module project uses this.

## 17.4 Interpolation

Given values at points, estimate the function in between:

- **Polynomial interpolation** through n + 1 points gives the unique polynomial of degree n. With **equally spaced** points and large n it oscillates wildly near the ends (the **Runge phenomenon**); with **Chebyshev points**, clustered towards the ends, it converges beautifully for smooth functions.
- **Piecewise linear**: simple, robust, but only continuous, with corners at the data points.
- **Cubic splines**: piecewise cubics with continuous first and second derivatives. Computing one requires a tridiagonal solve (Module 15's Thomas algorithm) for the second derivatives at the knots. The standard for smooth interpolation of data.

```fortran
module interp
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function lagrange(xs, ys, x)        ! evaluates the interpolating polynomial at x
        real(dp), intent(in) :: xs(:), ys(:), x
        real(dp) :: term
        integer :: i, j
        lagrange = 0.0_dp
        do i = 1, size(xs)
            term = ys(i)
            do j = 1, size(xs)
                if (j /= i) term = term * (x - xs(j)) / (xs(i) - xs(j))
            end do
            lagrange = lagrange + term
        end do
    end function lagrange

    elemental real(dp) function runge(x)
        real(dp), intent(in) :: x
        runge = 1.0_dp / (1.0_dp + 25.0_dp * x * x)
    end function runge
end module interp

program runge_phenomenon
    use interp
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), allocatable :: xe(:), xc(:), xt(:)
    real(dp) :: err_e, err_c
    integer :: n, i
    xt = [(-1.0_dp + 2.0_dp * i / 1000.0_dp, i = 0, 1000)]          ! test points
    print '(a)', '  degree   max error (equispaced)   max error (Chebyshev)'
    do n = 4, 24, 4
        xe = [(-1.0_dp + 2.0_dp * i / n, i = 0, n)]
        xc = [(cos((2 * i + 1) * pi / (2 * n + 2)), i = 0, n)]
        err_e = 0.0_dp
        err_c = 0.0_dp
        do i = 1, size(xt)
            err_e = max(err_e, abs(lagrange(xe, runge(xe), xt(i)) - runge(xt(i))))
            err_c = max(err_c, abs(lagrange(xc, runge(xc), xt(i)) - runge(xt(i))))
        end do
        print '(i7, es20.3, es23.3)', n, err_e, err_c
    end do
end program runge_phenomenon
```

With equispaced points the error *grows* with the degree (to over 250 at degree 24); with Chebyshev points it shrinks steadily. More data doesn't help if you interpolate it badly.

:::quiz multi
Which statements about interpolation and fitting are correct?
- [x] Increasing the degree of interpolation through equally spaced points can make the error worse
- [ ] A cubic spline through n points is a single polynomial of degree n − 1
- [x] Solving the normal equations squares the condition number of the fitting problem
- [x] Fitting y = A e^(−γt) can be turned into a linear fit of log y against t
- [ ] Least squares should be used to fit a curve that must pass exactly through every data point
> A spline is piecewise cubic. Least squares deliberately does *not* pass through every point; that's interpolation.
:::

## 17.5 Sorting and searching

Sorting is everywhere in data processing: medians and percentiles, histogramming, neighbour lists, removing duplicates. The insertion sort of Module 5 is O(n²), fine for 100 elements and hopeless for 10⁷. **Merge sort** splits the array, sorts both halves recursively and merges them in O(n log n), and is **stable** (equal keys keep their order). Quicksort is usually a little faster but has an O(n²) worst case.

Often you need an **index sort** (argsort): a permutation `idx` such that `x(idx)` is sorted, so that other arrays (masses, labels) can be reordered consistently. Sorting the indices instead of the data is also cheaper when records are large.

:::widget sortviz
:::

On sorted data, **binary search** finds a value (or the interval containing it, as needed for table lookup and spline evaluation) in O(log n) steps.

:::exercise Merge sort with an index array
In a module `sorting`, write `subroutine argsort(x, idx)` that returns in `idx` the permutation that sorts the real array `x` in increasing order, **stably**, using a recursive merge sort on the indices (compare `x(idx(i))` values; keep the original order for equal values). Also write `integer function lower_bound(sorted, v)`: the first position i with `sorted(i) >= v` (size(sorted) + 1 if there is none), by binary search.

```fortran starter
module sorting
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine argsort(x, idx)
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: idx(:)
        integer :: i
        idx = [(i, i = 1, size(x))]
    end subroutine argsort

    pure integer function lower_bound(sorted, v)
        real(dp), intent(in) :: sorted(:), v
        lower_bound = count(sorted < v)
    end function lower_bound
end module sorting
```

```fortran solution
module sorting
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine argsort(x, idx)
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: idx(:)
        integer :: i, work(size(x))
        idx = [(i, i = 1, size(x))]
        call merge_sort(1, size(x))
    contains
        recursive subroutine merge_sort(lo, hi)
            integer, intent(in) :: lo, hi
            integer :: mid, i, j, k
            if (hi - lo < 1) return
            mid = (lo + hi) / 2
            call merge_sort(lo, mid)
            call merge_sort(mid + 1, hi)
            i = lo
            j = mid + 1
            k = lo
            do while (i <= mid .and. j <= hi)
                if (x(idx(j)) < x(idx(i))) then      ! strict: equal keys take the left one (stable)
                    work(k) = idx(j)
                    j = j + 1
                else
                    work(k) = idx(i)
                    i = i + 1
                end if
                k = k + 1
            end do
            work(k:k + mid - i) = idx(i:mid)          ! leftovers (at most one of these is non-empty)
            k = k + mid - i + 1
            work(k:k + hi - j) = idx(j:hi)
            idx(lo:hi) = work(lo:hi)
        end subroutine merge_sort
    end subroutine argsort

    pure integer function lower_bound(sorted, v)
        real(dp), intent(in) :: sorted(:), v
        integer :: lo, hi, mid
        lo = 1
        hi = size(sorted) + 1                         ! the answer is in [lo, hi]
        do while (lo < hi)
            mid = (lo + hi) / 2
            if (sorted(mid) < v) then
                lo = mid + 1
            else
                hi = mid
            end if
        end do
        lower_bound = lo
    end function lower_bound
end module sorting
```

```fortran tests
program test_sorting
    use sorting
    use check_mod
    implicit none
    real(dp) :: x(8), big(10000), s(5)
    integer :: idx(8), ib(10000), i
    x = [3.0_dp, 1.0_dp, 2.0_dp, 1.0_dp, 5.0_dp, 2.0_dp, 0.5_dp, 1.0_dp]
    call argsort(x, idx)
    call check_eq('permutation', idx, [7, 2, 4, 8, 3, 6, 1, 5])
    call check('sorted values', all(x(idx(2:)) >= x(idx(:7))))
    call random_number(big)
    call argsort(big, ib)
    call check('10000 random values sorted', all(big(ib(2:)) >= big(ib(:9999))))
    call check('idx is a permutation', all([(count(ib == i) == 1, i = 1, 10000)]))
    s = [1.0_dp, 2.0_dp, 2.0_dp, 4.0_dp, 8.0_dp]
    call check_eq('lower_bound(2) is the first 2', lower_bound(s, 2.0_dp), 2)
    call check_eq('lower_bound(3)', lower_bound(s, 3.0_dp), 4)
    call check_eq('lower_bound(0.5)', lower_bound(s, 0.5_dp), 1)
    call check_eq('lower_bound(9) is past the end', lower_bound(s, 9.0_dp), 6)
    call check_done()
end program test_sorting
```

**Line by line.** `merge_sort` is an internal procedure of `argsort`, so it sees `x`, `idx` and the work array by host association; only the range bounds are passed. The merge takes from the right half only when its value is **strictly** smaller, which keeps equal values in their original order: the three 1.0s at positions 2, 4 and 8 come out as 2, 4, 8. After the main loop one half may have leftovers; the two array assignments copy them (an empty section copies nothing). `lower_bound` keeps the invariant that the answer lies in [lo, hi] and halves that interval each step: about log₂ n comparisons.
:::

## 17.6 The fast Fourier transform

The **discrete Fourier transform** (DFT) of N samples is

X_k = Σ_{n=0}^{N−1} x_n e^(−2πi kn/N),  k = 0, …, N − 1.

Computed directly it costs O(N²). The **fast Fourier transform** (FFT) of Cooley and Tukey splits the sum into even and odd samples, each a DFT of half the length:

X_k = E_k + e^(−2πik/N) O_k,  X_{k+N/2} = E_k − e^(−2πik/N) O_k,

and recursing gives O(N log N): for N = 10⁶, a factor of 50 000 faster. It's among the most important algorithms ever devised: it makes spectral analysis, convolution, spectral PDE solvers and plane-wave electronic-structure codes possible.

```fortran
module fft_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    recursive function fft(x) result(xf)              ! radix-2, size(x) must be a power of 2
        complex(dp), intent(in) :: x(:)
        complex(dp) :: xf(size(x)), e(size(x) / 2), o(size(x) / 2), tw
        integer :: n, k
        n = size(x)
        if (n == 1) then
            xf = x
            return
        end if
        e = fft(x(1::2))                              ! samples 0, 2, 4, ... (Fortran indices 1, 3, 5, ...)
        o = fft(x(2::2))
        do k = 0, n / 2 - 1
            tw = exp(cmplx(0.0_dp, -2.0_dp * pi * k / n, dp)) * o(k + 1)
            xf(k + 1) = e(k + 1) + tw
            xf(k + 1 + n / 2) = e(k + 1) - tw
        end do
    end function fft

    function dft(x) result(xf)                        ! the O(N^2) definition, for checking
        complex(dp), intent(in) :: x(:)
        complex(dp) :: xf(size(x))
        integer :: n, j, k
        n = size(x)
        do k = 0, n - 1
            xf(k + 1) = sum([(x(j + 1) * exp(cmplx(0.0_dp, -2.0_dp * pi * j * k / n, dp)), j = 0, n - 1)])
        end do
    end function dft
end module fft_mod

program fft_demo
    use fft_mod
    implicit none
    integer, parameter :: n = 64
    complex(dp) :: x(n), xf(n)
    real(dp) :: t(n), power(0:n / 2)
    integer :: j
    t = [(real(j, dp) / n, j = 0, n - 1)]                        ! one second sampled at 64 Hz
    x = cmplx(sin(2 * pi * 5 * t) + 0.5_dp * cos(2 * pi * 12 * t), 0.0_dp, dp)
    xf = fft(x)
    print '(a, es10.2)', 'max |FFT - DFT| = ', maxval(abs(xf - dft(x)))
    print '(a, es10.2)', 'Parseval: sum|x|^2 - sum|X|^2/N = ', sum(abs(x)**2) - sum(abs(xf)**2) / n
    power = abs(xf(1:n / 2 + 1))**2 / n**2
    power(1:n / 2 - 1) = 2 * power(1:n / 2 - 1)                  ! one-sided spectrum
    print '(a)', 'frequencies with power > 1e-6 (Hz, power):'
    do j = 0, n / 2
        if (power(j) > 1.0e-6_dp) print '(i6, f10.4)', j, power(j)
    end do
end program fft_demo
```

The spectrum shows exactly two lines: 5 Hz with power 0.5 (amplitude 1: a sine of amplitude A has mean square A²/2) and 12 Hz with power 0.125 (amplitude 0.5). Things to know about real spectra:

- **Resolution**: frequency bins are 1/T apart, where T is the record length. To separate two close frequencies, record longer.
- **Nyquist and aliasing**: sampling at rate fₛ can only represent frequencies below fₛ/2. Higher frequencies **alias** to lower ones and can't be distinguished afterwards, so filter before sampling.
- **Leakage**: a frequency that isn't an exact multiple of 1/T spreads into neighbouring bins. Multiplying the data by a **window** (Hann, Hamming) reduces the leakage at the cost of slightly wider peaks.
- **Parseval's theorem**: total power is the same in time and frequency, Σ|xₙ|² = (1/N)Σ|X_k|², a useful check of normalisation conventions.

In production use **FFTW** (C, with a Fortran 2003 interface), Intel MKL's DFTI, or vendor GPU libraries; they handle any N, real-to-complex transforms with half the work, and multi-dimensional transforms, and run many times faster than this recursive version.

## Challenge questions

**1.** Newton's method on f(x) = x² converges only linearly to the root x = 0, not quadratically. Why, and what's the general lesson?

:::answer Answer
x = 0 is a double root: f′(0) = 0 as well. Newton gives xₖ₊₁ = xₖ − xₖ²/(2xₖ) = xₖ/2, so the error only halves each step. Quadratic convergence requires f′(x*) ≠ 0 (a simple root). At a root of multiplicity m, Newton converges linearly with ratio (m − 1)/m; the modified step x − m f/f′ restores quadratic convergence if m is known. Multiple or nearly multiple roots are also ill-conditioned: f is flat there, so the root is poorly determined by noisy function values.
:::

**2.** A signal sampled at 100 Hz contains a 70 Hz component. Where does it appear in the FFT spectrum, and how should this be avoided?

:::answer Answer
The Nyquist frequency is 50 Hz, so 70 Hz can't be represented. It **aliases** to |70 − 100| = 30 Hz, where it is indistinguishable from a genuine 30 Hz signal. After sampling nothing can undo this. The cure is to remove content above the Nyquist frequency *before* sampling, with an analogue anti-aliasing low-pass filter, or to sample faster (at least 140 Hz, and in practice with a margin).
:::

**3.** Why can a minimum of a smooth function be located only to about 10⁻⁸ in double precision, whereas a root can be found to 10⁻¹⁶?

:::answer Answer
Near a simple root f(x) ≈ f′(x*)(x − x*), so f changes linearly and its sign changes are detectable for |x − x*| down to the level of rounding errors in f, about ε|x*|. Near a minimum f(x) ≈ f(x*) + ½f″(x*)(x − x*)², which differs from f(x*) by less than the rounding error ε|f(x*)| whenever |x − x*| ≲ √ε·√(2|f(x*)|/|f″|), about 10⁻⁸ in relative terms. Function values can't distinguish points closer than that. To locate a minimum more accurately, find the root of the derivative f′ instead, if it's available.
:::

## Module project: a spectrum analyser for a damped signal

**Goal.** A noisy measurement contains two damped oscillations:

x(t) = 1.0 e^(−0.3t) sin(2π·7.3 t) + 0.4 e^(−0.3t) cos(2π·19.6 t) + noise,

sampled at 256 Hz for 4 s (1024 samples). Write a program that:

1. applies a Hann window and computes the power spectrum with the FFT;
2. finds the spectral peaks (local maxima above a threshold);
3. refines each peak frequency beyond the bin resolution (0.25 Hz) by fitting a parabola through the logarithm of the three highest bins;
4. estimates the damping rate γ of the strongest component by isolating its band (zeroing all other bins), transforming back, and fitting a straight line to the logarithm of the envelope (the analytic signal);
5. compares everything with the true values.

:::answer Full solution with line-by-line explanation
```fortran
module spectral
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    recursive function fft(x, sgn) result(xf)          ! sgn = -1: forward, +1: inverse (unnormalised)
        complex(dp), intent(in) :: x(:)
        integer, intent(in) :: sgn
        complex(dp) :: xf(size(x)), e(size(x) / 2), o(size(x) / 2), tw
        integer :: n, k
        n = size(x)
        if (n == 1) then
            xf = x
            return
        end if
        e = fft(x(1::2), sgn)
        o = fft(x(2::2), sgn)
        do k = 0, n / 2 - 1
            tw = exp(cmplx(0.0_dp, sgn * 2.0_dp * pi * k / n, dp)) * o(k + 1)
            xf(k + 1) = e(k + 1) + tw
            xf(k + 1 + n / 2) = e(k + 1) - tw
        end do
    end function fft

    !> Uniform pseudo-random numbers from a simple LCG, so the "noise" is reproducible everywhere.
    function lcg_uniform(n, seed) result(u)
        integer, intent(in) :: n
        integer, intent(inout) :: seed
        real(dp) :: u(n)
        integer :: i
        do i = 1, n
            seed = modulo(1103515245 * modulo(seed, 65536) + 12345, 2147483647)
            u(i) = real(seed, dp) / 2147483647.0_dp
        end do
    end function lcg_uniform

    !> Least-squares straight line y = a + b x.
    subroutine line_fit(x, y, a, b)
        real(dp), intent(in) :: x(:), y(:)
        real(dp), intent(out) :: a, b
        real(dp) :: xm, ym
        xm = sum(x) / size(x)
        ym = sum(y) / size(y)
        b = sum((x - xm) * (y - ym)) / sum((x - xm)**2)
        a = ym - b * xm
    end subroutine line_fit
end module spectral

program spectrum_analyser
    use spectral
    implicit none
    integer, parameter :: n = 1024
    real(dp), parameter :: fs = 256.0_dp, gamma_true = 0.3_dp
    real(dp), parameter :: f_true(2) = [7.3_dp, 19.6_dp], a_true(2) = [1.0_dp, 0.4_dp]
    real(dp) :: t(n), x(n), window(n), power(0:n / 2), df, delta, f_peak, alpha, beta, gma
    real(dp) :: a_fit, b_fit, env(n)
    complex(dp) :: xf(n), band(n), analytic(n)
    integer :: j, k, seed, n_peaks, k_main, i0, i1

    t = [(real(j, dp) / fs, j = 0, n - 1)]
    seed = 2024
    x = a_true(1) * exp(-gamma_true * t) * sin(2 * pi * f_true(1) * t) &
      + a_true(2) * exp(-gamma_true * t) * cos(2 * pi * f_true(2) * t) &
      + 0.05_dp * (lcg_uniform(n, seed) - 0.5_dp)                  ! small uniform noise
    df = fs / n
    print '(a, f6.3, a, f6.1, a)', 'bin width ', df, ' Hz, Nyquist ', fs / 2, ' Hz'

    ! --- 1. windowed power spectrum
    window = 0.5_dp * (1.0_dp - cos(2 * pi * [(real(j, dp), j = 0, n - 1)] / (n - 1)))    ! Hann
    xf = fft(cmplx(x * window, 0.0_dp, dp), -1)
    power = abs(xf(1:n / 2 + 1))**2

    ! --- 2 and 3. peaks, refined by parabolic interpolation of log power
    print '(/, a)', 'peak   bin    f (bin)   f (refined)   true'
    n_peaks = 0
    k_main = 0
    do k = 2, n / 2 - 1
        if (power(k) > power(k - 1) .and. power(k) >= power(k + 1) .and. power(k) > 1.0e-3_dp * maxval(power)) then
            n_peaks = n_peaks + 1
            alpha = log(power(k - 1))
            beta = log(power(k))
            gma = log(power(k + 1))
            delta = 0.5_dp * (alpha - gma) / (alpha - 2 * beta + gma)       ! vertex offset, in bins
            f_peak = (k + delta) * df
            print '(i4, i6, f10.3, f13.4, f9.2)', n_peaks, k, k * df, f_peak, &
                  f_true(minloc(abs(f_true - f_peak), dim=1))
            if (k_main == 0) k_main = k                                       ! the lower peak is the stronger
        end if
    end do

    ! --- 4. damping of the main component from the envelope of its analytic signal
    xf = fft(cmplx(x, 0.0_dp, dp), -1)                    ! unwindowed this time
    band = (0.0_dp, 0.0_dp)
    i0 = k_main - 12                                      ! keep +-3 Hz around the peak, positive frequencies only
    i1 = k_main + 12
    band(i0 + 1:i1 + 1) = 2.0_dp * xf(i0 + 1:i1 + 1)      ! doubling gives the analytic signal
    analytic = fft(band, +1) / n                          ! inverse transform
    env = abs(analytic)                                   ! the envelope A e^(-gamma t)
    i0 = n / 8                                            ! avoid both ends, where filtering distorts
    i1 = 7 * n / 8
    call line_fit(t(i0:i1), log(env(i0:i1)), a_fit, b_fit)
    print '(/, a, f8.4, a, f6.3)', 'damping rate from envelope: ', -b_fit, '   true: ', gamma_true
    print '(a, f8.4, a, f6.3)', 'amplitude from envelope:    ', exp(a_fit), '   true: ', a_true(1)
end program spectrum_analyser
```

**The signal.** Two exponentially damped oscillations plus a little uniform noise from a hand-written linear congruential generator, so every compiler produces the same "random" data (Module 18 discusses proper random number generation). The frequencies 7.3 and 19.6 Hz deliberately fall between bins (multiples of 0.25 Hz), the realistic and harder case.

**Windowing.** Without a window the abrupt start and end of the record act like multiplying by a rectangle, whose spectrum has slowly decaying side lobes: power leaks across the spectrum, and a weak peak can be hidden in the leakage of a strong one. The Hann window tapers both ends to zero and suppresses the side lobes dramatically, at the price of a main lobe about two bins wide.

**Peak refinement.** A peak's true position lies between bins. For a Gaussian-like peak the logarithm of the power is nearly a parabola, and the vertex of the parabola through three points (α, β, γ) at offsets −1, 0, +1 lies at δ = ½(α − γ)/(α − 2β + γ). This recovers the frequencies to a few hundredths of a bin. The damping also broadens the peaks slightly, which is why the refinement isn't exact.

**Damping from the analytic signal.** Keeping only the positive-frequency bins around one peak (and doubling them) and transforming back gives the **analytic signal** A(t)e^(iφ(t)) of that component; its modulus is the envelope A e^(−γt), free of the oscillation. A straight-line fit to log(envelope) gives −γ as the slope and log A as the intercept. The ends of the record are excluded because the sharp band filter makes the envelope ring there. The result recovers γ ≈ 0.3 and A ≈ 1 to within a few per cent.

**Extensions.** Replace the recursive FFT by an iterative in-place version with bit-reversal and compare speed for N = 2²⁰; implement a non-linear least-squares (Levenberg–Marquardt) fit of the full model to the data and compare its parameters with this spectral approach; add white noise of increasing strength and find where the second peak can no longer be detected.
:::
