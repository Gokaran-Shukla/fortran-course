---
title: Differential Equations and Integration
part: Part III · I/O and Numerical Methods
focus: ★★★ Core
time: 10 h
summary: Numerical integration from the trapezoidal and Simpson rules to Romberg extrapolation and Gauss–Legendre quadrature, and how to measure the order of a method; ordinary differential equations as first-order systems; explicit Euler, midpoint and classical Runge–Kutta; local and global error and convergence studies; adaptive step-size control with an embedded Runge–Kutta pair (Dormand–Prince 5(4)); stiffness, stability regions and implicit methods (backward Euler, trapezoidal rule); symplectic integrators for Hamiltonian systems and why they conserve energy over long times. Project: a Kepler orbit with eccentricity 0.9 integrated for 100 periods with fixed-step RK4, adaptive Dormand–Prince and Störmer–Verlet, comparing energy, angular momentum, orbit precession and cost.
---

Calculus is continuous; computers aren't. Integrals become weighted sums and differential equations become step-by-step updates. This module covers the methods every computational scientist uses, how to check that they converge at the rate theory predicts, and how to pick the right one: adaptive for accuracy, implicit for stiffness, symplectic for long-time Hamiltonian dynamics.

## 16.1 Quadrature and the order of a method

A quadrature rule approximates ∫ₐᵇ f(x) dx by Σ wᵢ f(xᵢ). With step h:

| Rule | Error | Exact for polynomials of degree |
|---|---|---|
| Trapezoidal | O(h²) | 1 |
| Simpson | O(h⁴) | 3 |
| n-point Gauss–Legendre | O(h²ⁿ) per panel | 2n − 1 |

A method has **order p** if its error behaves like C·hᵖ. You can *measure* p: halve h and the error drops by 2ᵖ, so p ≈ log₂(e(h)/e(h/2)). Always check this on a problem with a known answer; a method that converges at the wrong rate has a bug.

```fortran
module quadrature
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    abstract interface
        pure real(dp) function func(x)
            import :: dp
            real(dp), intent(in) :: x
        end function func
    end interface
contains
    real(dp) function trapezoid(f, a, b, n)
        procedure(func) :: f
        real(dp), intent(in) :: a, b
        integer, intent(in) :: n
        real(dp) :: h
        integer :: i
        h = (b - a) / n
        trapezoid = 0.5_dp * (f(a) + f(b))
        do i = 1, n - 1
            trapezoid = trapezoid + f(a + i * h)
        end do
        trapezoid = trapezoid * h
    end function trapezoid

    real(dp) function simpson(f, a, b, n)       ! n even
        procedure(func) :: f
        real(dp), intent(in) :: a, b
        integer, intent(in) :: n
        real(dp) :: h
        integer :: i
        h = (b - a) / n
        simpson = f(a) + f(b)
        do i = 1, n - 1
            simpson = simpson + merge(4.0_dp, 2.0_dp, mod(i, 2) == 1) * f(a + i * h)
        end do
        simpson = simpson * h / 3.0_dp
    end function simpson

    pure real(dp) function integrand(x)
        real(dp), intent(in) :: x
        integrand = exp(x) * cos(x)
    end function integrand
end module quadrature

program convergence_order
    use quadrature
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: exact, et, es, et_old, es_old
    integer :: n
    exact = (exp(pi) * (cos(pi) + sin(pi)) - 1.0_dp) / 2.0_dp     ! integral of e^x cos x on [0, pi]
    print '(a)', '    n    trapezoid error  order   Simpson error  order'
    et_old = 0.0_dp
    es_old = 0.0_dp
    n = 4
    do while (n <= 1024)
        et = abs(trapezoid(integrand, 0.0_dp, pi, n) - exact)
        es = abs(simpson(integrand, 0.0_dp, pi, n) - exact)
        if (n == 4) then
            print '(i6, es15.3, 8x, es15.3)', n, et, es
        else
            print '(i6, es15.3, f7.2, es15.3, f7.2)', n, et, log(et_old / et) / log(2.0_dp), &
                  es, log(es_old / es) / log(2.0_dp)
        end if
        et_old = et
        es_old = es
        n = 2 * n
    end do
end program convergence_order
```

The measured orders settle at 2 and 4. At the finest grids Simpson's error reaches rounding level and the "order" becomes noise: another reason to stop refining once the error is near ε.

:::quiz single
In a convergence study, the error of a new integration method goes from 3.2 × 10⁻⁵ to 4.0 × 10⁻⁶ when the step is halved. What is its order, and what error do you expect at a quarter of the original step?
- [ ] Order 2; about 1 × 10⁻⁶
- [x] Order 3; about 5 × 10⁻⁷
- [ ] Order 4; about 2.5 × 10⁻⁷
- [ ] Order 8; about 5 × 10⁻⁷
> The error dropped by a factor 8 = 2³, so p = 3, and the next halving should divide it by 8 again: 4.0 × 10⁻⁶ / 8 = 5 × 10⁻⁷. (A factor 8 per halving is order 3, not 8.)
:::

**Romberg integration** applies Richardson extrapolation (Module 4) to the trapezoidal rule: combining T(h) and T(h/2) as (4T(h/2) − T(h))/3 cancels the h² term (giving Simpson), and repeating the idea cancels h⁴, h⁶, …, converging extremely fast for smooth integrands.

**Gauss–Legendre quadrature** chooses the nodes as well as the weights, and n points integrate polynomials up to degree 2n − 1 exactly. For smooth functions it's the most efficient rule, which is why it's used inside finite-element codes and for basis-function integrals.

:::exercise Gauss–Legendre nodes and weights
Write `subroutine gauss_legendre(n, x, w)` in a module `gauss` that computes the n nodes and weights on [−1, 1]. The nodes are the roots of the Legendre polynomial Pₙ. For each root:

1. start from the guess xᵢ = cos(π(i − 0.25)/(n + 0.5));
2. refine with Newton's method, evaluating Pₙ and its derivative with the recurrence P₀ = 1, P₁ = x, (k+1)P_{k+1} = (2k+1)x P_k − k P_{k−1}, and P′ₙ = n(x Pₙ − P_{n−1})/(x² − 1);
3. the weight is wᵢ = 2/((1 − xᵢ²) P′ₙ(xᵢ)²).

Also write `gauss_integrate(f, a, b, n)` that maps the rule to [a, b] (x → (b−a)/2 · x + (a+b)/2, weights scaled by (b−a)/2).

```fortran starter
module gauss
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    abstract interface
        pure real(dp) function func(x)
            import :: dp
            real(dp), intent(in) :: x
        end function func
    end interface
contains
    subroutine gauss_legendre(n, x, w)
        integer, intent(in) :: n
        real(dp), intent(out) :: x(n), w(n)
        x = 0.0_dp
        w = 2.0_dp / n
    end subroutine gauss_legendre

    real(dp) function gauss_integrate(f, a, b, n)
        procedure(func) :: f
        real(dp), intent(in) :: a, b
        integer, intent(in) :: n
        gauss_integrate = (b - a) * f(0.5_dp * (a + b)) + 0 * n
    end function gauss_integrate
end module gauss
```

```fortran solution
module gauss
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    abstract interface
        pure real(dp) function func(x)
            import :: dp
            real(dp), intent(in) :: x
        end function func
    end interface
contains
    subroutine gauss_legendre(n, x, w)
        integer, intent(in) :: n
        real(dp), intent(out) :: x(n), w(n)
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: z, p0, p1, p2, dp_n, dz
        integer :: i, k, it
        do i = 1, n
            z = cos(pi * (i - 0.25_dp) / (n + 0.5_dp))
            do it = 1, 100
                p0 = 1.0_dp
                p1 = z
                do k = 1, n - 1                              ! recurrence up to P_n (in p1)
                    p2 = ((2 * k + 1) * z * p1 - k * p0) / (k + 1)
                    p0 = p1
                    p1 = p2
                end do
                if (n == 1) p0 = 1.0_dp
                dp_n = n * (z * p1 - p0) / (z * z - 1.0_dp)  ! derivative P'_n(z)
                dz = p1 / dp_n
                z = z - dz
                if (abs(dz) < 1.0e-15_dp) exit
            end do
            p0 = 1.0_dp                                      ! final P_n and P'_n at the converged root
            p1 = z
            do k = 1, n - 1
                p2 = ((2 * k + 1) * z * p1 - k * p0) / (k + 1)
                p0 = p1
                p1 = p2
            end do
            dp_n = n * (z * p1 - p0) / (z * z - 1.0_dp)
            x(i) = z
            w(i) = 2.0_dp / ((1.0_dp - z * z) * dp_n**2)
        end do
    end subroutine gauss_legendre

    real(dp) function gauss_integrate(f, a, b, n)
        procedure(func) :: f
        real(dp), intent(in) :: a, b
        integer, intent(in) :: n
        real(dp) :: x(n), w(n)
        integer :: i
        call gauss_legendre(n, x, w)
        gauss_integrate = 0.0_dp
        do i = 1, n
            gauss_integrate = gauss_integrate + w(i) * f(0.5_dp * (b - a) * x(i) + 0.5_dp * (a + b))
        end do
        gauss_integrate = 0.5_dp * (b - a) * gauss_integrate
    end function gauss_integrate
end module gauss

module test_functions
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function poly7(x)
        real(dp), intent(in) :: x
        poly7 = 3 * x**7 - x**4 + 2 * x - 1
    end function poly7
    pure real(dp) function gaussian(x)
        real(dp), intent(in) :: x
        gaussian = exp(-x * x)
    end function gaussian
end module test_functions
```

```fortran tests
program test_gauss
    use gauss
    use test_functions
    use check_mod
    implicit none
    real(dp) :: x(4), w(4), x2(2), w2(2)
    call gauss_legendre(2, x2, w2)
    call check_close('2-point nodes are -+1/sqrt(3)', abs(x2), [1.0_dp, 1.0_dp] / sqrt(3.0_dp), 1.0e-14_dp)
    call check_close('2-point weights are 1', w2, [1.0_dp, 1.0_dp], 1.0e-14_dp)
    call gauss_legendre(4, x, w)
    call check_close('weights sum to 2', sum(w), 2.0_dp, 1.0e-14_dp)
    call check_close('nodes are symmetric', sum(x), 0.0_dp, 1.0e-14_dp)
    call check_close('4 points integrate degree 7 exactly on [0, 2]', gauss_integrate(poly7, 0.0_dp, 2.0_dp, 4), &
                     3 * 2.0_dp**8 / 8 - 2.0_dp**5 / 5 + 4.0_dp - 2.0_dp, 1.0e-11_dp)
    call check_close('10 points: error function integral', gauss_integrate(gaussian, 0.0_dp, 1.0_dp, 10), &
                     sqrt(acos(-1.0_dp)) / 2 * erf(1.0_dp), 1.0e-14_dp)
    call check_done()
end program test_gauss
```

**Line by line.** The Legendre polynomials are evaluated by their three-term recurrence, which is stable and costs O(n) per evaluation; after the loop `p1` holds Pₙ(z) and `p0` holds Pₙ₋₁(z), exactly what the derivative formula needs. The initial guess (from the asymptotic distribution of the roots) is close enough that Newton converges quadratically in a few steps. The weight formula comes from the theory of orthogonal polynomials. The tests check the textbook 2-point rule (±1/√3, weights 1), symmetry, exactness for a degree-7 polynomial with 4 points, and 10 points against the error function: Gauss–Legendre reaches machine precision with remarkably few function evaluations.
:::

## 16.2 ODEs as first-order systems

Every ODE solver works on systems of first-order equations **y′ = f(t, y)**, where y is a vector. Higher-order equations are rewritten by introducing derivatives as new unknowns: Newton's law m x″ = F(x, x′) becomes y = (x, v), y′ = (v, F/m). The solver then needs only a function that evaluates f.

## 16.3 Runge–Kutta methods

| Method | Stages (f calls per step) | Order |
|---|---|---|
| Explicit Euler: y + h f(t, y) | 1 | 1 |
| Midpoint (RK2) | 2 | 2 |
| Classical RK4 | 4 | 4 |
| Dormand–Prince 5(4) | 7 (6 with FSAL) | 5, with an embedded 4th-order error estimate |

The **local error** (made in one step) of an order-p method is O(h^(p+1)); after T/h steps the **global error** is O(hᵖ). Doubling the work of RK4 (halving h) reduces its error 16-fold, which is why higher-order methods win whenever the solution is smooth.

```fortran
module rk_methods
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function f(t, y) result(dydt)                ! the test problem y'' = -y as a system
        real(dp), intent(in) :: t, y(2)
        real(dp) :: dydt(2)
        dydt = [y(2), -y(1)]
        if (t < -huge(t)) dydt = 0.0_dp               ! (t unused; silences -Wunused-dummy-argument)
    end function f

    pure function euler_step(t, y, h) result(yn)
        real(dp), intent(in) :: t, y(2), h
        real(dp) :: yn(2)
        yn = y + h * f(t, y)
    end function euler_step

    pure function midpoint_step(t, y, h) result(yn)
        real(dp), intent(in) :: t, y(2), h
        real(dp) :: yn(2)
        yn = y + h * f(t + h / 2, y + h / 2 * f(t, y))
    end function midpoint_step

    pure function rk4_step(t, y, h) result(yn)
        real(dp), intent(in) :: t, y(2), h
        real(dp) :: yn(2), k1(2), k2(2), k3(2), k4(2)
        k1 = f(t, y)
        k2 = f(t + h / 2, y + h / 2 * k1)
        k3 = f(t + h / 2, y + h / 2 * k2)
        k4 = f(t + h, y + h * k3)
        yn = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    end function rk4_step
end module rk_methods

program rk_convergence
    use rk_methods
    implicit none
    real(dp), parameter :: t_end = 10.0_dp
    real(dp) :: y1(2), y2(2), y4(2), exact(2), h, e1(3), e_old(3)
    integer :: n, i, level
    exact = [cos(t_end), -sin(t_end)]
    print '(a)', '     steps   Euler err  order   midpoint   order     RK4 err  order'
    e_old = 0.0_dp
    do level = 0, 5
        n = 100 * 2**level
        h = t_end / n
        y1 = [1.0_dp, 0.0_dp]
        y2 = y1
        y4 = y1
        do i = 0, n - 1
            y1 = euler_step(i * h, y1, h)
            y2 = midpoint_step(i * h, y2, h)
            y4 = rk4_step(i * h, y4, h)
        end do
        e1 = [norm2(y1 - exact), norm2(y2 - exact), norm2(y4 - exact)]
        if (level == 0) then
            print '(i10, 3(es11.2, 7x))', n, e1
        else
            print '(i10, 3(es11.2, f7.2))', n, (e1(i), log(e_old(i) / e1(i)) / log(2.0_dp), i = 1, 3)
        end if
        e_old = e1
    end do
end program rk_convergence
```

The orders come out as 1, 2 and 4. For a target accuracy of 10⁻⁸, Euler would need about 10¹⁰ steps, RK4 a few thousand.

## 16.4 Adaptive step-size control

Real problems have quiet stretches and violent bursts (a comet at perihelion, a chemical reaction igniting). A fixed step is either wasteful in the quiet parts or inaccurate in the bursts. **Embedded Runge–Kutta pairs** compute two solutions of different orders from the same stages; their difference estimates the local error *err*, and the step is adjusted to keep it at the tolerance:

h_new = h · min(5, max(0.2, 0.9 · (tol/err)^(1/(p+1))))

A step with err > tol is rejected and retried with the smaller h. The safety factor 0.9 and the limits on the change keep the controller from oscillating. The Dormand–Prince 5(4) pair is the standard choice (MATLAB's `ode45`, SciPy's `RK45`); the module project implements it.

## 16.5 Stiffness and implicit methods

An ODE is **stiff** when it contains very fast, strongly damped components alongside the slow dynamics you care about: chemical kinetics with rates differing by 10¹⁰, heat conduction on a fine grid, circuits with tiny time constants. For y′ = λy with λ = −10⁶, explicit Euler is only stable if |1 + hλ| ≤ 1, i.e. h ≤ 2 × 10⁻⁶, even after the fast component has died out completely. Every explicit method has such a bounded **stability region**.

**Implicit methods** evaluate f at the new point:

- **Backward Euler**: y_{n+1} = y_n + h f(t_{n+1}, y_{n+1}). For y′ = λy, y_{n+1} = y_n/(1 − hλ), which decays for **every** h > 0 when λ < 0 (A-stable, and even L-stable: very stiff components are damped strongly).
- **Trapezoidal rule (Crank–Nicolson)**: average of the explicit and implicit slopes. Second order and A-stable, but very stiff components are barely damped and may oscillate in sign.

The price: each step solves an equation for y_{n+1}, a linear system for linear problems and Newton's method for nonlinear ones (with the Jacobian ∂f/∂y). Production stiff solvers (BDF methods, as in CVODE and LSODE, which is written in Fortran) combine implicit formulas with adaptive order and step size.

:::exercise Explicit versus implicit on a stiff problem
The equation y′ = −k (y − cos t), y(0) = 0, with large k, quickly relaxes onto the slow curve y ≈ cos t. In a module `stiff`, write three functions that integrate it from t = 0 to t = `t_end` with `n` equal steps and return y(t_end):

- `explicit_euler(k, t_end, n)`: y ← y + h·(−k)(y − cos t);
- `backward_euler(k, t_end, n)`: solve y_{n+1} = y_n − hk(y_{n+1} − cos t_{n+1}) for y_{n+1} (it's linear, so there's a closed formula);
- `trapezoidal(k, t_end, n)`: y_{n+1} = y_n − (hk/2)[(y_n − cos t_n) + (y_{n+1} − cos t_{n+1})], again solved in closed form.

```fortran starter
module stiff
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function explicit_euler(k, t_end, n)
        real(dp), intent(in) :: k, t_end
        integer, intent(in) :: n
        explicit_euler = k * t_end * n
    end function explicit_euler

    pure real(dp) function backward_euler(k, t_end, n)
        real(dp), intent(in) :: k, t_end
        integer, intent(in) :: n
        backward_euler = k * t_end * n
    end function backward_euler

    pure real(dp) function trapezoidal(k, t_end, n)
        real(dp), intent(in) :: k, t_end
        integer, intent(in) :: n
        trapezoidal = k * t_end * n
    end function trapezoidal
end module stiff
```

```fortran solution
module stiff
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function explicit_euler(k, t_end, n) result(y)
        real(dp), intent(in) :: k, t_end
        integer, intent(in) :: n
        real(dp) :: h
        integer :: i
        h = t_end / n
        y = 0.0_dp
        do i = 0, n - 1
            y = y - h * k * (y - cos(i * h))
        end do
    end function explicit_euler

    pure real(dp) function backward_euler(k, t_end, n) result(y)
        real(dp), intent(in) :: k, t_end
        integer, intent(in) :: n
        real(dp) :: h
        integer :: i
        h = t_end / n
        y = 0.0_dp
        do i = 1, n                                  ! y_new (1 + hk) = y + hk cos(t_new)
            y = (y + h * k * cos(i * h)) / (1.0_dp + h * k)
        end do
    end function backward_euler

    pure real(dp) function trapezoidal(k, t_end, n) result(y)
        real(dp), intent(in) :: k, t_end
        integer, intent(in) :: n
        real(dp) :: h, a
        integer :: i
        h = t_end / n
        a = 0.5_dp * h * k
        y = 0.0_dp
        do i = 1, n                                  ! y_new (1 + a) = y (1 - a) + a (cos t_old + cos t_new)
            y = (y * (1.0_dp - a) + a * (cos((i - 1) * h) + cos(i * h))) / (1.0_dp + a)
        end do
    end function trapezoidal
end module stiff
```

```fortran tests
program test_stiff
    use stiff
    use check_mod
    implicit none
    real(dp), parameter :: k = 1.0e4_dp, t_end = 2.0_dp
    real(dp) :: slow
    slow = (k * k * cos(t_end) + k * sin(t_end)) / (k * k + 1.0_dp)   ! the slow solution (transient gone)
    call check('explicit Euler blows up with h = 0.02', abs(explicit_euler(k, t_end, 100)) > 1.0e10_dp)
    call check_close('explicit Euler fine with h = 1e-4', explicit_euler(k, t_end, 20000), slow, 1.0e-4_dp)
    call check_close('backward Euler fine with h = 0.02', backward_euler(k, t_end, 100), slow, 1.0e-4_dp)
    call check('trapezoidal is stable with h = 0.02', abs(trapezoidal(k, t_end, 100)) < 2.0_dp)
    call check('...but its transient is barely damped', abs(trapezoidal(k, t_end, 100) - slow) > 1.0e-2_dp)
    call check_close('trapezoidal accurate with h = 1e-3', trapezoidal(k, t_end, 2000), slow, 1.0e-4_dp)
    call check_close('backward Euler, a single step of 2', backward_euler(k, t_end, 1), &
                     k * 2 * cos(t_end) / (1 + k * 2), 1.0e-12_dp)
    call check_done()
end program test_stiff
```

**Line by line.** With k = 10⁴, explicit Euler needs h < 2/k = 2 × 10⁻⁴ to be stable; with h = 0.02 the error is multiplied by |1 − hk| = 199 every step and explodes, even though the solution itself is smooth. Both implicit methods are **stable** at h = 0.02, a hundred times larger than explicit Euler's limit. After the initial transient the exact solution follows the slow curve (k²cos t + k sin t)/(k² + 1), which the tests compare with. Backward Euler damps the transient (y starts at 0, the slow curve at 1) by a factor 1/(1 + hk) ≈ 1/200 per step, so it's gone after one step. The trapezoidal rule damps it by (1 − a)/(1 + a) with a = hk/2 = 100, about −0.98: the error flips sign every step and shrinks only 2% each time, so after 100 steps it's still visible. This is the difference between **A-stability** (no blow-up) and **L-stability** (stiff components are killed): for very stiff problems prefer backward Euler or BDF methods, or use the trapezoidal rule with steps small enough that hk is moderate. The implicit updates are closed-form because f is linear in y; for nonlinear f each step needs Newton's method.
:::

## 16.6 Symplectic integrators

Hamiltonian systems (planets, molecules, charged particles) conserve energy and phase-space volume. Generic methods like RK4 don't respect that structure: their energy error is small but **drifts** steadily, so over 10⁹ steps of a molecular dynamics run the system heats up or cools down. **Symplectic** integrators preserve the geometric structure exactly; their energy error stays **bounded** and oscillates for exponentially long times, because they exactly conserve a nearby "shadow" Hamiltonian H̃ = H + O(h²).

The most important is **Störmer–Verlet** (velocity Verlet), already used in Module 10:

v_{½} = v + (h/2) a(x),  x_{new} = x + h v_{½},  v_{new} = v_{½} + (h/2) a(x_{new})

It's second order, needs one force evaluation per step, is time-reversible, and is the integrator of nearly every molecular dynamics code (Module 26). Higher-order symplectic methods are built by composing Verlet steps with special weights (Yoshida, Forest–Ruth).

:::quiz multi
Which statements are correct?
- [x] Halving the step of a 4th-order method reduces its global error by about 16
- [x] A stiff problem forces explicit methods to take tiny steps for stability, not accuracy
- [ ] Implicit methods are always more accurate than explicit ones of the same order
- [x] Velocity Verlet keeps the energy error bounded over very long runs
- [ ] An adaptive solver guarantees that the global error is below the tolerance
> Implicit methods buy stability, not accuracy. Adaptive solvers control the *local* error per step; the global error is usually of the same order but isn't guaranteed, especially for chaotic problems.
:::

## Challenge questions

**1.** Simulating the solar system for a billion years, you must choose between RK4 with a tiny fixed step and second-order Verlet with a larger step. Which, and why?

:::answer Answer
Verlet (or a higher-order symplectic method, and in practice a symplectic map such as Wisdom–Holman that treats the Keplerian part exactly). RK4's energy error grows roughly linearly with time, so over 10⁹ years the orbits drift (planets spiral in or out), no matter how small the error per orbit. Verlet's energy error stays bounded because it exactly conserves a shadow Hamiltonian, so the orbits remain qualitatively right indefinitely; its phase (position along the orbit) error grows, but only linearly, and the orbital elements stay stable. For long-term Hamiltonian dynamics, structure preservation matters more than local accuracy.
:::

**2.** An adaptive integrator for a chemical kinetics problem keeps taking steps of 10⁻¹² s even though nothing visibly changes. What's happening, and what should you do?

:::answer Answer
The problem is stiff: some reactions have time constants of 10⁻¹² s. Their components have already decayed, but an explicit method's stability limit still forces h ≈ 10⁻¹² s, and the error controller detects the incipient instability as a large error estimate and keeps shrinking the step. Switch to an implicit stiff solver (BDF, Rosenbrock, or backward Euler/trapezoidal with Newton iterations and an analytic or numerical Jacobian), which can take steps set by the accuracy of the slow dynamics.
:::

**3.** Why does Gauss–Legendre quadrature with n points integrate polynomials of degree 2n − 1 exactly, while the trapezoidal rule with n points manages only degree 1?

:::answer Answer
An n-point rule has 2n free parameters (n nodes and n weights), so it can be made to satisfy 2n conditions: exactness for 1, x, …, x^(2n−1). Rules with fixed, equally spaced nodes only choose the n weights, giving at most degree n − 1 (Newton–Cotes; the composite trapezoidal rule uses only degree 1 per panel). Choosing the nodes as the roots of the Legendre polynomial Pₙ achieves the maximum: any polynomial of degree ≤ 2n − 1 can be written as q·Pₙ + r with deg q, r < n, and the q·Pₙ part integrates to zero by orthogonality while vanishing at the nodes.
:::

## Module project: a Kepler orbit, three ways

**Goal.** Integrate a planet around a star (G M = 1, so the period of an orbit with semi-major axis 1 is 2π) on a highly eccentric orbit, e = 0.9, starting at aphelion, for 100 periods. Compare:

1. **RK4** with a fixed step;
2. **Dormand–Prince 5(4)** with adaptive step control;
3. **Störmer–Verlet** with a fixed step.

For each, report the number of force evaluations, the relative energy error, the angular momentum error, and the final position error. Plot-ready output: write the adaptive step sizes along one orbit to show how they shrink at perihelion.

:::answer Full solution with line-by-line explanation
```fortran
module kepler
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    implicit none
    integer(int64) :: n_evals = 0
contains
    function accel(x) result(a)                       ! gravitational acceleration, GM = 1
        real(dp), intent(in) :: x(2)
        real(dp) :: a(2), r
        r = norm2(x)
        a = -x / r**3
        n_evals = n_evals + 1
    end function accel

    function deriv(y) result(dy)                     ! y = (x, y, vx, vy)
        real(dp), intent(in) :: y(4)
        real(dp) :: dy(4)
        dy(1:2) = y(3:4)
        dy(3:4) = accel(y(1:2))
    end function deriv

    pure real(dp) function energy(y)
        real(dp), intent(in) :: y(4)
        energy = 0.5_dp * sum(y(3:4)**2) - 1.0_dp / norm2(y(1:2))
    end function energy

    pure real(dp) function ang_mom(y)
        real(dp), intent(in) :: y(4)
        ang_mom = y(1) * y(4) - y(2) * y(3)
    end function ang_mom

    subroutine rk4(y, h)
        real(dp), intent(inout) :: y(4)
        real(dp), intent(in) :: h
        real(dp) :: k1(4), k2(4), k3(4), k4(4)
        k1 = deriv(y)
        k2 = deriv(y + h / 2 * k1)
        k3 = deriv(y + h / 2 * k2)
        k4 = deriv(y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    end subroutine rk4

    subroutine verlet(y, h, a)                       ! a: acceleration at the current position (reused)
        real(dp), intent(inout) :: y(4), a(2)
        real(dp), intent(in) :: h
        y(3:4) = y(3:4) + h / 2 * a
        y(1:2) = y(1:2) + h * y(3:4)
        a = accel(y(1:2))
        y(3:4) = y(3:4) + h / 2 * a
    end subroutine verlet

    !> Adaptive Dormand-Prince 5(4) from t to t_end with relative/absolute tolerance tol.
    subroutine dopri5(y, t, t_end, tol, h, n_accept, n_reject, log_unit)
        real(dp), intent(inout) :: y(4), t, h
        real(dp), intent(in) :: t_end, tol
        integer, intent(out) :: n_accept, n_reject
        integer, intent(in), optional :: log_unit       ! if present, log t, h and r for every step
        real(dp), parameter :: a21 = 1.0_dp / 5
        real(dp), parameter :: a31 = 3.0_dp / 40, a32 = 9.0_dp / 40
        real(dp), parameter :: a41 = 44.0_dp / 45, a42 = -56.0_dp / 15, a43 = 32.0_dp / 9
        real(dp), parameter :: a51 = 19372.0_dp / 6561, a52 = -25360.0_dp / 2187, &
                               a53 = 64448.0_dp / 6561, a54 = -212.0_dp / 729
        real(dp), parameter :: a61 = 9017.0_dp / 3168, a62 = -355.0_dp / 33, a63 = 46732.0_dp / 5247, &
                               a64 = 49.0_dp / 176, a65 = -5103.0_dp / 18656
        real(dp), parameter :: b1 = 35.0_dp / 384, b3 = 500.0_dp / 1113, b4 = 125.0_dp / 192, &
                               b5 = -2187.0_dp / 6784, b6 = 11.0_dp / 84
        real(dp), parameter :: e1 = 71.0_dp / 57600, e3 = -71.0_dp / 16695, e4 = 71.0_dp / 1920, &
                               e5 = -17253.0_dp / 339200, e6 = 22.0_dp / 525, e7 = -1.0_dp / 40
        real(dp) :: k1(4), k2(4), k3(4), k4(4), k5(4), k6(4), k7(4), y5(4), err_vec(4), sc(4), err
        n_accept = 0
        n_reject = 0
        k1 = deriv(y)
        do while (t < t_end)
            h = min(h, t_end - t)
            k2 = deriv(y + h * a21 * k1)
            k3 = deriv(y + h * (a31 * k1 + a32 * k2))
            k4 = deriv(y + h * (a41 * k1 + a42 * k2 + a43 * k3))
            k5 = deriv(y + h * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4))
            k6 = deriv(y + h * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5))
            y5 = y + h * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6)    ! 5th-order solution
            k7 = deriv(y5)                                                    ! FSAL: reused next step
            err_vec = h * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * k7)
            sc = tol + tol * max(abs(y), abs(y5))                             ! mixed abs/rel scale
            err = sqrt(sum((err_vec / sc)**2) / 4)
            if (err <= 1.0_dp) then                                           ! accept
                t = t + h
                y = y5
                k1 = k7
                n_accept = n_accept + 1
                if (present(log_unit)) write (log_unit, '(f12.6, es12.4, f10.5)') t, h, norm2(y(1:2))
            else
                n_reject = n_reject + 1
            end if
            h = h * min(5.0_dp, max(0.2_dp, 0.9_dp * err**(-0.2_dp)))         ! 1/(p+1) with p = 4
        end do
    end subroutine dopri5
end module kepler

program kepler_three_ways
    use kepler
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), e = 0.9_dp
    integer, parameter :: n_orbits = 100
    real(dp) :: y0(4), y(4), e0, l0, t, h, t_end, a(2), worst
    integer :: i, n_steps, n_acc, n_rej, u

    ! aphelion of an orbit with semi-major axis 1: r = 1 + e, speed sqrt((1 - e)/(1 + e))
    y0 = [1.0_dp + e, 0.0_dp, 0.0_dp, sqrt((1.0_dp - e) / (1.0_dp + e))]
    e0 = energy(y0)
    l0 = ang_mom(y0)
    t_end = n_orbits * 2.0_dp * pi
    print '(a, f8.4, a, f8.4, a, i0, a)', 'e = ', e, ', E0 = ', e0, ', ', n_orbits, ' periods'
    print '(a)', 'method            force evals  |dE/E| end  |dE/E| max   |dL/L|  position error'

    n_steps = 200000                                           ! RK4, fixed step
    h = t_end / n_steps
    y = y0
    n_evals = 0
    worst = 0.0_dp
    do i = 1, n_steps
        call rk4(y, h)
        worst = max(worst, abs((energy(y) - e0) / e0))
    end do
    call report('RK4 (fixed)    ')

    y = y0                                                     ! Dormand-Prince, adaptive
    t = 0.0_dp
    h = 0.01_dp
    n_evals = 0
    call dopri5(y, t, t_end, 1.0e-10_dp, h, n_acc, n_rej)
    worst = -1.0_dp                                            ! not tracked inside the solver
    call report('DOPRI5 (adapt) ')
    print '(a, i0, a, i0, a)', '                  (', n_acc, ' accepted and ', n_rej, ' rejected steps)'

    n_steps = 800000                                           ! Verlet, fixed step
    h = t_end / n_steps
    y = y0
    n_evals = 0
    a = accel(y(1:2))
    worst = 0.0_dp
    do i = 1, n_steps
        call verlet(y, h, a)
        worst = max(worst, abs((energy(y) - e0) / e0))
    end do
    call report('Verlet (fixed) ')

    open (newunit=u, file='steps.dat', status='replace', action='write')   ! step sizes along one orbit
    y = y0
    t = 0.0_dp
    h = 0.01_dp
    call dopri5(y, t, 2.0_dp * pi, 1.0e-10_dp, h, n_acc, n_rej, u)
    close (u)
    call summarise_steps('steps.dat')
contains
    subroutine report(name)
        character(len=*), intent(in) :: name
        if (worst < 0.0_dp) then
            print '(a, i14, es12.3, a, 2es12.3)', name, n_evals, abs((energy(y) - e0) / e0), '         -  ', &
                  abs((ang_mom(y) - l0) / l0), norm2(y(1:2) - y0(1:2))
        else
            print '(a, i14, 4es12.3)', name, n_evals, abs((energy(y) - e0) / e0), worst, &
                  abs((ang_mom(y) - l0) / l0), norm2(y(1:2) - y0(1:2))
        end if
    end subroutine report

    subroutine summarise_steps(fname)
        character(len=*), intent(in) :: fname
        integer :: uu, ios, n
        real(dp) :: tt, hh, rr, h_min, h_max, r_at_min, r_at_max
        open (newunit=uu, file=fname, status='old', action='read')
        n = 0
        h_min = huge(1.0_dp)
        h_max = 0.0_dp
        r_at_min = 0.0_dp
        r_at_max = 0.0_dp
        do
            read (uu, *, iostat=ios) tt, hh, rr
            if (ios /= 0) exit
            n = n + 1
            if (hh < h_min) then
                h_min = hh
                r_at_min = rr
            end if
            if (hh > h_max .and. tt < 6.0_dp) then      ! ignore the final, truncated step
                h_max = hh
                r_at_max = rr
            end if
        end do
        close (uu, status='delete')
        print '(/, a, i0, a)', 'one orbit with DOPRI5: ', n, ' steps'
        print '(a, es10.3, a, f6.3)', '  smallest step ', h_min, ' at r = ', r_at_min
        print '(a, es10.3, a, f6.3)', '  largest step  ', h_max, ' at r = ', r_at_max
    end subroutine summarise_steps
end program kepler_three_ways
```

**The orbit.** With GM = 1 and semi-major axis a = 1, the period is 2π and the energy is −1/2a = −0.5. Starting at aphelion r = a(1 + e) = 1.9 with the vis-viva speed √((1 − e)/(1 + e)), the planet falls to perihelion r = 0.1, where it moves 19 times faster and the force is 361 times stronger. That variation is what makes this problem hard for fixed steps.

**Counting work.** The module variable `n_evals` counts force evaluations, the honest measure of cost (each RK4 step needs 4, each Dormand–Prince step 6 thanks to FSAL, each Verlet step 1). (`accel` modifies a module variable, so it can't be `pure`; neither can anything that calls it.)

**Dormand–Prince.** The coefficients are the standard DOPRI5 tableau. The stage times c₂ … c₇ (1/5, 3/10, 4/5, 8/9, 1, 1) don't appear because the Kepler problem is autonomous: f doesn't depend on t. `y5` is the 5th-order solution; `err_vec` uses the difference between the 5th- and embedded 4th-order weights (the `e` coefficients) directly. The error is measured relative to a mixed absolute/relative scale and normalised so that err ≤ 1 means "within tolerance". **FSAL** (first same as last): the stage `k7`, evaluated at the new point, is the next step's `k1`, saving one evaluation per step. The step controller is the formula of section 16.4 with exponent 1/5.

**Results.** RK4 and Verlet get the same budget of 800 000 force evaluations:

- **RK4** ends with a relative energy error of about 10⁻³, and the error is also its maximum: it has grown steadily, orbit after orbit, always in the same direction (numerical dissipation). The planet is 0.13 away from where it should be.
- **DOPRI5** uses five times fewer evaluations and is ten thousand times more accurate (energy error ~10⁻⁷, position error ~10⁻⁵), because it spends its steps where they're needed. Along one orbit it takes 279 steps, ranging from 8 × 10⁻⁴ at perihelion (r = 0.1) to 0.095 near aphelion, a ratio of more than 100.
- **Verlet** shows the symplectic signature. During each perihelion passage its energy error briefly reaches about 10⁻³ (the *max* column), comparable to RK4's, but it returns to almost zero (3 × 10⁻¹³) every time the planet is back at aphelion: the error oscillates instead of accumulating. Angular momentum is conserved to rounding error, because Verlet conserves it exactly for any central force. Its position error (0.03) is a phase error: the planet is on the right orbit, slightly ahead of or behind schedule.

Run 1000 orbits and RK4's energy error grows tenfold while Verlet's peak error stays the same. All methods also make the orbit **precess** slightly: a numerical artefact, since the exact Kepler orbit is closed, and a sensitive diagnostic of integration error.

**Extensions.** Add a second planet and check total energy and momentum; implement adaptive time steps for Verlet (which breaks symplecticity unless done carefully: compare); add the general-relativistic correction 3L²/(c²r⁴) to the force and measure the perihelion precession per orbit (Mercury's 43″ per century).
:::
