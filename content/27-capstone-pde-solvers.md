---
title: "Capstone: PDE Solvers"
part: Part VI · Capstones and Practice
focus: ★★★ Core
time: 12 h
summary: Solving partial differential equations on grids. The three classes (elliptic, parabolic, hyperbolic) and what each needs; finite differences in two dimensions with ghost and boundary cells; verification with manufactured solutions and measured convergence rates; the heat equation with explicit and Crank–Nicolson time stepping; advection, upwinding, the CFL condition and numerical diffusion; the Poisson equation with Jacobi, Gauss–Seidel and SOR iterations and why they slow down on fine grids; geometric multigrid, the optimal solver. Project: a 2-D Poisson solver comparing Jacobi, red–black SOR and a multigrid V-cycle, verified to second-order accuracy with a manufactured solution.
---

Most of physics and engineering is written as partial differential equations: heat flow, diffusion, electrostatics, fluid flow, elasticity, the Schrödinger equation. Fortran's whole-array syntax, column-major multi-dimensional arrays and speed make it a natural language for PDE solvers, and many of the major codes in weather, climate, combustion and astrophysics are written in it. This capstone builds the classical solvers and the techniques for verifying them.

## 27.1 Three kinds of PDE

| Class | Example | Physics | Numerical character |
|---|---|---|---|
| Elliptic | −∇²u = f (Poisson) | steady states, potentials | a large linear system; information travels everywhere at once |
| Parabolic | u_t = κ∇²u (heat) | diffusion | time stepping; explicit methods need Δt ∝ h² |
| Hyperbolic | u_t + c u_x = 0 (advection), u_tt = c²∇²u (waves) | transport, waves | time stepping; Δt ∝ h (CFL); preserving sharp fronts is hard |

On a grid with spacing h, the second derivative becomes the familiar three-point (in 2-D, five-point) stencil:

∇²u ≈ (u_{i+1,j} + u_{i−1,j} + u_{i,j+1} + u_{i,j−1} − 4u_{i,j}) / h²,

with a truncation error O(h²). In Fortran, store the grid including its boundary, `u(0:n+1, 0:n+1)`, so the stencil applies to every interior point `u(1:n, 1:n)` with array sections and no special cases.

## 27.2 Verification with manufactured solutions

How do you know a PDE solver is right when you don't know the solution of the problem you care about? The **method of manufactured solutions**: choose any smooth function, say u(x, y) = sin(πx) sin(πy), compute what source term it implies (here f = −∇²u = 2π² u), solve with that source, and compare with the chosen u. Then **refine the grid**: for a second-order method, halving h must divide the error by about 4. An error that doesn't fall at the predicted rate reveals bugs that "plausible-looking" output never would, such as a wrong boundary treatment, an off-by-one in a stencil, or a missing factor of h². Every solver in this module is checked this way.

## 27.3 Time-dependent problems

**Heat equation, explicit (FTCS).** u ← u + κΔt ∇²u. Simple, but stable only if κΔt/h² ≤ 1/2 in 1-D (1/4 in 2-D): halving h forces four times as many steps (Modules 21 and 24 used this scheme).

**Heat equation, Crank–Nicolson.** Average the explicit and implicit Laplacians: (I − ½κΔt∇²)u^{n+1} = (I + ½κΔt∇²)uⁿ. It's second order in time and unconditionally stable; in 1-D each step is one tridiagonal solve (Module 15's Thomas algorithm). In 2-D, the **ADI** (alternating direction implicit) method splits each step into tridiagonal solves along x and then along y.

**Advection** u_t + c u_x = 0 moves a profile at speed c without changing its shape. The centred difference is unstable with forward Euler; the **upwind** scheme takes the difference on the side the information comes from:

u_i ← u_i − (cΔt/h)(u_i − u_{i−1})  for c > 0.

It's stable when the **Courant number** ν = cΔt/h ≤ 1 (the **CFL condition**: in one step, information mustn't travel further than one cell), and exactly conservative, but first-order: it smears sharp fronts by **numerical diffusion**. Higher-order schemes with limiters (Lax–Wendroff with flux limiters, WENO) keep fronts sharp without oscillations.

:::quiz single
An advection code uses c = 340 m/s on a grid with h = 1 cm. What is the largest stable time step for the explicit upwind scheme?
- [ ] About 0.34 s
- [ ] About 3.4 ms
- [x] About 29 µs
- [ ] About 0.29 µs
> The CFL condition c·Δt/h ≤ 1 gives Δt ≤ h/c = 0.01 m / 340 m/s ≈ 2.9 × 10⁻⁵ s. Halving h halves the allowed step.
:::

:::exercise Upwind advection and the CFL condition
Write `subroutine advect_upwind(u, nu, n_steps)` in a module `advection` that advances the periodic array `u` (cells 1..n) by `n_steps` upwind steps with Courant number `nu` = cΔt/h (c > 0), using `cshift` for the periodic upstream neighbour. Each step: u ← u − ν(u − u_{i−1}).

```fortran starter
module advection
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine advect_upwind(u, nu, n_steps)
        real(dp), intent(inout) :: u(:)
        real(dp), intent(in) :: nu
        integer, intent(in) :: n_steps
        integer :: k
        do k = 1, n_steps
            u = u - 0.5_dp * nu * (cshift(u, 1) - cshift(u, -1))    ! centred: unstable
        end do
    end subroutine advect_upwind
end module advection
```

```fortran solution
module advection
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine advect_upwind(u, nu, n_steps)
        real(dp), intent(inout) :: u(:)
        real(dp), intent(in) :: nu
        integer, intent(in) :: n_steps
        integer :: k
        do k = 1, n_steps
            u = u - nu * (u - cshift(u, -1))     ! cshift(u, -1)(i) = u(i-1), periodic
        end do
    end subroutine advect_upwind
end module advection
```

```fortran tests
program test_advection
    use advection
    use check_mod
    implicit none
    integer, parameter :: n = 100
    real(dp) :: u(n), u0(n)
    integer :: i
    u0 = [(merge(1.0_dp, 0.0_dp, i > 20 .and. i <= 40), i = 1, n)]       ! a square pulse
    u = u0
    call advect_upwind(u, 1.0_dp, 30)
    call check_close('nu = 1 shifts exactly by one cell per step', u, cshift(u0, -30), 1.0e-14_dp)
    u = u0
    call advect_upwind(u, 0.5_dp, 200)
    call check_close('mass is conserved', sum(u), sum(u0), 1.0e-12_dp)
    call check('no new extrema (monotone)', maxval(u) <= 1.0_dp + 1.0e-14_dp .and. minval(u) >= -1.0e-14_dp)
    call check('the pulse is smeared by numerical diffusion', maxval(u) < 0.99_dp)
    u = u0
    call advect_upwind(u, 1.5_dp, 40)
    call check('nu = 1.5 violates CFL: blows up', maxval(abs(u)) > 1.0e3_dp)
    call check_done()
end program test_advection
```

**Line by line.** `cshift(u, -1)` shifts the array one place to the right with wrap-around, so element i of the result is u(i−1) and element 1 is u(n): periodic boundaries in one intrinsic. With ν = 1 the update becomes u_i ← u_{i−1} exactly, a perfect shift. With 0 < ν < 1 each new value is a convex combination of two old ones, so no new maxima or minima appear and the total is conserved, but the pulse spreads: numerical diffusion with coefficient ½ch(1 − ν). With ν > 1 the coefficient of u_i, 1 − ν, is negative, errors are amplified every step, and the solution explodes: the CFL condition is a hard limit. The starter's centred scheme is unstable for every ν with forward Euler.
:::

:::exercise A Crank–Nicolson step for the heat equation
Write `subroutine crank_nicolson(u, r)` in a module `cn_heat` that advances the 1-D heat equation u_t = u_xx by one Crank–Nicolson step on the interior points `u(1:n)` (boundary values u₀ = u_{n+1} = 0, not stored), where r = Δt/h². The step solves

−(r/2)u_{i−1}′ + (1 + r)u_i′ − (r/2)u_{i+1}′ = (r/2)u_{i−1} + (1 − r)u_i + (r/2)u_{i+1},

a tridiagonal system; solve it with the Thomas algorithm (Module 15) inside the subroutine. The test checks the decay of the mode sin(πx) against the exact CN amplification factor and stability at r = 50.

```fortran starter
module cn_heat
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine crank_nicolson(u, r)
        real(dp), intent(inout) :: u(:)
        real(dp), intent(in) :: r
        integer :: n
        n = size(u)
        u(2:n - 1) = u(2:n - 1) + r * (u(1:n - 2) - 2.0_dp * u(2:n - 1) + u(3:n))   ! explicit: unstable for r > 1/2
    end subroutine crank_nicolson
end module cn_heat
```

```fortran solution
module cn_heat
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine crank_nicolson(u, r)
        real(dp), intent(inout) :: u(:)
        real(dp), intent(in) :: r
        real(dp) :: rhs(size(u)), cp(size(u)), rp(size(u)), ext(0:size(u) + 1), a, b, m
        integer :: n, i
        n = size(u)
        ext = 0.0_dp
        ext(1:n) = u                                       ! zero boundary values around u
        rhs = 0.5_dp * r * ext(0:n - 1) + (1.0_dp - r) * ext(1:n) + 0.5_dp * r * ext(2:n + 1)
        a = -0.5_dp * r                                    ! off-diagonals
        b = 1.0_dp + r                                     ! diagonal
        cp(1) = a / b                                      ! Thomas algorithm, constant coefficients
        rp(1) = rhs(1) / b
        do i = 2, n
            m = b - a * cp(i - 1)
            cp(i) = a / m
            rp(i) = (rhs(i) - a * rp(i - 1)) / m
        end do
        u(n) = rp(n)
        do i = n - 1, 1, -1
            u(i) = rp(i) - cp(i) * u(i + 1)
        end do
    end subroutine crank_nicolson
end module cn_heat
```

```fortran tests
program test_cn
    use cn_heat
    use check_mod
    implicit none
    integer, parameter :: n = 49
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: u(n), mode(n), h, r, lam, g
    integer :: i, k
    h = 1.0_dp / (n + 1)
    mode = [(sin(pi * i * h), i = 1, n)]
    lam = -4.0_dp / h**2 * sin(pi * h / 2.0_dp)**2      ! eigenvalue of the discrete Laplacian
    r = 2.0_dp
    u = mode
    call crank_nicolson(u, r)
    g = (1.0_dp + 0.5_dp * r * h**2 * lam) / (1.0_dp - 0.5_dp * r * h**2 * lam)
    call check_close('one step multiplies sin(pi x) by the CN factor', u, g * mode, 1.0e-12_dp)
    u = mode
    do k = 1, 20
        call crank_nicolson(u, 50.0_dp)                  ! huge step: explicit would explode
    end do
    call check('stable at r = 50', maxval(abs(u)) <= 1.0_dp)
    call check_close('heat decays towards 0', maxval(abs(u)), 0.0_dp, 0.2_dp)
    call check_done()
end program test_cn
```

**Line by line.** The right-hand side is the explicit half step, computed with array sections on a copy padded with the zero boundary values, so the end points need no special cases. The left-hand side matrix is tridiagonal with constant coefficients −r/2, 1 + r, −r/2, and the Thomas algorithm solves it in O(n). Because sin(πx) is an eigenvector of the discrete Laplacian with eigenvalue λ = −(4/h²)sin²(πh/2), one CN step multiplies it by exactly (1 + rh²λ/2)/(1 − rh²λ/2), which the first test checks to rounding error. That factor has magnitude below 1 for every r > 0, so the scheme is stable even at r = 50 (a hundred times the explicit limit). For very large r it approaches −1 for short wavelengths: CN damps them only weakly (Module 16's A- versus L-stability).
:::

## 27.4 Elliptic problems: iterative solvers

The discrete Poisson equation is a sparse linear system with n² unknowns. Direct elimination costs too much for large grids (fill-in), so iterative methods are used:

- **Jacobi**: every point becomes the average of its neighbours plus the source term, all at once (needs a copy). Embarrassingly parallel, but slow.
- **Gauss–Seidel**: update in place, using new values as soon as they exist; about twice as fast. **Red–black** ordering (update all points with i + j even, then all odd) makes each half-sweep fully parallel and vectorisable.
- **SOR** (successive over-relaxation): overshoot each Gauss–Seidel update by a factor ω ∈ (1, 2); with the optimal ω ≈ 2/(1 + sin(πh)), the iteration count drops from O(n²) to O(n).

All of them have the same weakness: each sweep moves information only one cell, so **smooth error** components (long wavelengths) decay extremely slowly; the number of iterations grows with the grid size. Yet they're very good at removing **oscillatory** error components in a few sweeps. That observation is the key to multigrid.

:::quiz multi
Which statements about these solvers are correct?
- [x] Jacobi and Gauss–Seidel reduce high-frequency (oscillatory) error quickly but low-frequency error slowly
- [x] Red–black ordering lets Gauss–Seidel update half the points independently, in parallel
- [ ] SOR with ω > 2 converges faster still
- [x] Halving the grid spacing roughly quadruples the number of Jacobi iterations needed
- [ ] The explicit heat equation scheme is stable for any time step if the grid is fine enough
> SOR diverges for ω ≥ 2. The explicit heat scheme needs Δt ≤ h²/(4κ) in 2-D: finer grids make the limit stricter, not looser.
:::

## 27.5 Multigrid

**Geometric multigrid** uses a hierarchy of grids, each with twice the spacing of the one below. A **V-cycle** on grid h:

1. **pre-smooth**: a few Gauss–Seidel sweeps remove the oscillatory error;
2. compute the **residual** r = f + ∇²_h u (what the current u fails to satisfy);
3. **restrict** r to the coarse grid 2h (full weighting: a weighted average of the 9 fine points around each coarse point);
4. solve the coarse **error equation** −∇²_{2h} e = r, recursively with a V-cycle (on the coarsest grid, one point, solve exactly);
5. **prolongate** (interpolate) e back to the fine grid and add the correction: u ← u + e;
6. **post-smooth** a few sweeps.

Smooth error on the fine grid looks oscillatory on the coarse grid, where smoothing is effective again; recursion treats every scale on the grid where it's cheap to remove. Each V-cycle reduces the error by a roughly constant factor (often 10 or more) **independent of the grid size**, and costs O(N) operations (the coarse grids add only a third more work). Multigrid is therefore **optimal**: the total cost to reach a fixed accuracy is proportional to the number of unknowns. It's the engine of production elliptic solvers, and algebraic multigrid (AMG) extends it to unstructured problems.

## Challenge questions

**1.** A manufactured-solution test of a new 2-D Poisson solver gives errors 2.1e-3, 1.0e-3 and 5.2e-4 on grids with h = 1/16, 1/32 and 1/64. What does this suggest?

:::answer Answer
The error halves when h halves: the solver converges at first order, not the second order the five-point stencil should give. That points to a bug that introduces an O(h) error, typically at the boundary (a boundary value placed at the wrong position, half a cell off; a one-sided difference at the edge; a source term evaluated at cell corners instead of nodes) or a wrong scaling in part of the domain. It could also mean the iterative solver isn't converged tightly enough, so its algebraic error (decreasing with h by chance) dominates the discretisation error: check by tightening the tolerance. Never accept a solver whose observed order differs from the theory without understanding why.
:::

**2.** Why can't you simply take larger time steps with explicit Euler for the heat equation on a fine grid, and what are the alternatives?

:::answer Answer
Explicit Euler is stable only for κΔt/h² ≤ 1/4 in 2-D, so on a grid with h = 10⁻³ the time step must be below 2.5 × 10⁻⁷/κ regardless of the accuracy needed, and the number of steps grows like 1/h². The fine grid introduces fast-decaying short-wavelength modes, which make the problem stiff (Module 16). Alternatives: implicit methods (backward Euler, Crank–Nicolson, or ADI to keep the solves cheap), which are stable for any Δt so the step is set by accuracy; or explicit methods with extended stability regions (Runge–Kutta–Chebyshev). Each implicit step needs an elliptic solve, which is where multigrid comes in.
:::

**3.** Upwind advection of a sharp front gives a smeared but monotone profile; Lax–Wendroff gives a sharp front with oscillations next to it. Why can't a linear scheme be both second-order and free of oscillations?

:::answer Answer
Godunov's theorem: a linear scheme (whose update coefficients don't depend on the solution) that never creates new extrema (monotone) can be at most first-order accurate. Second-order linear schemes like Lax–Wendroff therefore produce oscillations near discontinuities. High-resolution schemes escape the theorem by being nonlinear: flux limiters, TVD, ENO and WENO schemes switch smoothly between a high-order flux in smooth regions and a first-order, monotone flux near steep gradients, depending on the local solution.
:::

## Module project: a 2-D Poisson solver with multigrid

**Goal.** Solve −∇²u = f on the unit square with u = 0 on the boundary, using the five-point stencil on an n × n interior grid (n = 2ᵏ − 1, h = 1/(n + 1)). Use the manufactured solution u = sin(πx) sin(πy), f = 2π² sin(πx) sin(πy). Implement and compare:

1. **Jacobi** iteration;
2. **red–black SOR** with the optimal ω;
3. a **multigrid V-cycle** with red–black Gauss–Seidel smoothing, full-weighting restriction and bilinear prolongation;

measuring iterations to reduce the residual by 10⁻⁸ and the discretisation error, on grids from 15 × 15 to 127 × 127, and verifying second-order convergence.

:::answer Full solution with line-by-line explanation
```fortran fast
module poisson
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    !> Residual r = f + laplacian(u) on the interior (zero on the boundary).
    subroutine residual(u, f, h, r)
        real(dp), intent(in) :: u(0:, 0:), f(0:, 0:), h
        real(dp), intent(out) :: r(0:, 0:)
        integer :: n
        n = size(u, 1) - 2
        r = 0.0_dp
        r(1:n, 1:n) = f(1:n, 1:n) + (u(0:n - 1, 1:n) + u(2:n + 1, 1:n) + u(1:n, 0:n - 1) &
                                     + u(1:n, 2:n + 1) - 4.0_dp * u(1:n, 1:n)) / h**2
    end subroutine residual

    real(dp) function rms(a)
        real(dp), intent(in) :: a(0:, 0:)
        rms = sqrt(sum(a**2) / size(a))
    end function rms

    !> One Jacobi sweep (whole-array form: all points from the old values).
    subroutine jacobi_sweep(u, f, h)
        real(dp), intent(inout) :: u(0:, 0:)
        real(dp), intent(in) :: f(0:, 0:), h
        integer :: n
        n = size(u, 1) - 2
        u(1:n, 1:n) = 0.25_dp * (u(0:n - 1, 1:n) + u(2:n + 1, 1:n) + u(1:n, 0:n - 1) &
                                 + u(1:n, 2:n + 1) + h**2 * f(1:n, 1:n))
    end subroutine jacobi_sweep

    !> One red-black Gauss-Seidel sweep with over-relaxation omega (omega = 1: plain GS).
    subroutine rb_sor_sweep(u, f, h, omega)
        real(dp), intent(inout) :: u(0:, 0:)
        real(dp), intent(in) :: f(0:, 0:), h, omega
        integer :: n, i, j, colour
        real(dp) :: gs
        n = size(u, 1) - 2
        do colour = 0, 1
            do j = 1, n
                do i = 1 + mod(j + colour, 2), n, 2          ! points with mod(i + j, 2) == colour
                    gs = 0.25_dp * (u(i - 1, j) + u(i + 1, j) + u(i, j - 1) + u(i, j + 1) + h**2 * f(i, j))
                    u(i, j) = u(i, j) + omega * (gs - u(i, j))
                end do
            end do
        end do
    end subroutine rb_sor_sweep

    !> Full-weighting restriction from fine (0:n+1) to coarse (0:nc+1), n = 2*nc + 1.
    subroutine restrict(fine, coarse)
        real(dp), intent(in) :: fine(0:, 0:)
        real(dp), intent(out) :: coarse(0:, 0:)
        integer :: nc, i, j, fi, fj
        nc = size(coarse, 1) - 2
        coarse = 0.0_dp
        do j = 1, nc
            fj = 2 * j
            do i = 1, nc
                fi = 2 * i
                coarse(i, j) = (4.0_dp * fine(fi, fj) &
                    + 2.0_dp * (fine(fi - 1, fj) + fine(fi + 1, fj) + fine(fi, fj - 1) + fine(fi, fj + 1)) &
                    + fine(fi - 1, fj - 1) + fine(fi + 1, fj - 1) + fine(fi - 1, fj + 1) + fine(fi + 1, fj + 1)) / 16.0_dp
            end do
        end do
    end subroutine restrict

    !> Bilinear prolongation of the coarse correction e, added to the fine u.
    subroutine prolongate_add(e, u)
        real(dp), intent(in) :: e(0:, 0:)
        real(dp), intent(inout) :: u(0:, 0:)
        integer :: nc, i, j
        nc = size(e, 1) - 2
        do j = 0, nc
            do i = 0, nc                                  ! coarse cell (i,j)-(i+1,j+1) -> 4 fine points
                u(2 * i, 2 * j) = u(2 * i, 2 * j) + e(i, j)
                u(2 * i + 1, 2 * j) = u(2 * i + 1, 2 * j) + 0.5_dp * (e(i, j) + e(i + 1, j))
                u(2 * i, 2 * j + 1) = u(2 * i, 2 * j + 1) + 0.5_dp * (e(i, j) + e(i, j + 1))
                u(2 * i + 1, 2 * j + 1) = u(2 * i + 1, 2 * j + 1) &
                    + 0.25_dp * (e(i, j) + e(i + 1, j) + e(i, j + 1) + e(i + 1, j + 1))
            end do
        end do
        u(0, :) = 0.0_dp                                  ! keep the Dirichlet boundary exactly
        u(:, 0) = 0.0_dp
        u(2 * nc + 2, :) = 0.0_dp
        u(:, 2 * nc + 2) = 0.0_dp
    end subroutine prolongate_add

    recursive subroutine v_cycle(u, f, h)
        real(dp), intent(inout) :: u(0:, 0:)
        real(dp), intent(in) :: f(0:, 0:), h
        real(dp), allocatable :: r(:, :), rc(:, :), ec(:, :)
        integer :: n, nc, k
        n = size(u, 1) - 2
        if (n == 1) then                                  ! coarsest grid: 1 unknown, solve exactly
            u(1, 1) = 0.25_dp * h**2 * f(1, 1)
            return
        end if
        do k = 1, 2
            call rb_sor_sweep(u, f, h, 1.0_dp)             ! pre-smoothing (Gauss-Seidel)
        end do
        nc = (n - 1) / 2
        allocate (r(0:n + 1, 0:n + 1), rc(0:nc + 1, 0:nc + 1), ec(0:nc + 1, 0:nc + 1))
        call residual(u, f, h, r)
        call restrict(r, rc)
        ec = 0.0_dp
        call v_cycle(ec, rc, 2.0_dp * h)                  ! coarse-grid error equation
        call prolongate_add(ec, u)
        do k = 1, 2
            call rb_sor_sweep(u, f, h, 1.0_dp)             ! post-smoothing
        end do
    end subroutine v_cycle
end module poisson

program poisson_comparison
    use poisson
    implicit none
    integer :: level, n, i, j, it
    real(dp), allocatable :: u(:, :), f(:, :), exact(:, :), r(:, :)
    real(dp) :: h, r0, omega, err, err_old
    print '(a)', '    n   Jacobi its   SOR its   MG cycles    max error   order'
    err_old = 0.0_dp
    do level = 4, 7
        n = 2**level - 1
        h = 1.0_dp / (n + 1)
        allocate (u(0:n + 1, 0:n + 1), f(0:n + 1, 0:n + 1), exact(0:n + 1, 0:n + 1), r(0:n + 1, 0:n + 1))
        do j = 0, n + 1
            do i = 0, n + 1
                exact(i, j) = sin(pi * i * h) * sin(pi * j * h)
            end do
        end do
        f = 2.0_dp * pi**2 * exact
        u = 0.0_dp
        call residual(u, f, h, r)
        r0 = rms(r)
        write (*, '(i5)', advance='no') n

        it = 0                                            ! Jacobi (capped: it gets very slow)
        do while (rms(r) > 1.0e-8_dp * r0 .and. it < 20000)
            call jacobi_sweep(u, f, h)
            it = it + 1
            if (mod(it, 10) == 0) call residual(u, f, h, r)
        end do
        if (it < 20000) then
            write (*, '(i12)', advance='no') it
        else
            write (*, '(a12)', advance='no') '> 20000'
        end if

        u = 0.0_dp                                        ! red-black SOR, optimal omega
        omega = 2.0_dp / (1.0_dp + sin(pi * h))
        call residual(u, f, h, r)
        it = 0
        do while (rms(r) > 1.0e-8_dp * r0)
            call rb_sor_sweep(u, f, h, omega)
            it = it + 1
            call residual(u, f, h, r)
        end do
        write (*, '(i10)', advance='no') it

        u = 0.0_dp                                        ! multigrid V-cycles
        call residual(u, f, h, r)
        it = 0
        do while (rms(r) > 1.0e-8_dp * r0)
            call v_cycle(u, f, h)
            it = it + 1
            call residual(u, f, h, r)
        end do
        err = maxval(abs(u - exact))
        if (err_old > 0.0_dp) then
            print '(i12, es13.3, f8.2)', it, err, log(err_old / err) / log(2.0_dp)
        else
            print '(i12, es13.3)', it, err
        end if
        err_old = err
        deallocate (u, f, exact, r)
    end do
end program poisson_comparison
```

**Grid and boundaries.** Arrays include the boundary, `u(0:n+1, 0:n+1)`, with the Dirichlet values (zero) stored there and never updated, so every stencil works on array sections. Dummy arguments declared `u(0:, 0:)` keep the zero lower bound inside the procedures. The grid sizes n = 2ᵏ − 1 nest: the coarse grid of n = 2n_c + 1 points has n_c points, with coarse point I at fine point 2I.

**Jacobi** is one whole-array statement: the right-hand side is evaluated completely before assignment, which is exactly Jacobi's "use only old values". **Red–black SOR** sweeps the even points (i + j even), then the odd ones, each of which only needs neighbours of the other colour, so each half-sweep could run in parallel; the start index `1 + mod(j + colour, 2)` selects the right points in each column. The inner loop runs over i, the first index, for stride-1 access.

**Multigrid.** `residual`, `restrict`, the recursive call on the coarse error equation and `prolongate_add` implement the V-cycle steps of section 27.5 directly. Full weighting averages the 3 × 3 fine points around each coarse point with weights 4, 2 and 1 (sixteenths); bilinear prolongation copies coincident points and averages neighbours for points between them. On the coarsest grid (one unknown) the equation 4u/h² = f is solved exactly. Work arrays are allocated per level; for a production code you'd allocate the hierarchy once.

**Results.**

- **Jacobi** needs 950 sweeps on the 15 × 15 grid and four times more each time n doubles (3820, 15 290); on the 127 × 127 grid it doesn't reach the tolerance within the 20 000-sweep cap.
- **SOR** with the optimal ω needs 61, 126, 259 and 532 sweeps: about twice as many per refinement, i.e. O(n).
- **Multigrid** needs 7 V-cycles on every grid: grid-independent convergence, the hallmark of an optimal method. Each V-cycle costs about as much as a few sweeps, so on the largest grid multigrid is hundreds of times faster than Jacobi.
- The **discretisation error** decreases by a factor of 4.0 per refinement: the measured order is 2.00, confirming the second-order five-point stencil and the correctness of the whole pipeline.

**Extensions.** Use the multigrid V-cycle as a preconditioner for conjugate gradients (Module 15); add full multigrid (FMG), which starts from the coarsest grid and reaches discretisation accuracy in one pass; solve the heat equation with backward Euler, using a V-cycle for each implicit step; parallelise the smoothers with OpenMP (Module 23), which red–black ordering makes straightforward.
:::
