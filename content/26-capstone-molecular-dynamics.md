---
title: "Capstone: Molecular Dynamics"
part: Part VI · Capstones and Practice
focus: ★★★ Core
time: 12 h
summary: A complete molecular-dynamics code for a Lennard-Jones fluid such as liquid argon, built from the pieces of the course. Reduced units; an fcc starting lattice and Maxwell–Boltzmann velocities with zero total momentum; periodic boundaries and the minimum-image convention; the truncated and shifted potential; forces and the virial; velocity-Verlet integration and energy conservation; temperature and pressure; a velocity-rescaling thermostat for equilibration; measuring the radial distribution function g(r), the mean-square displacement and the diffusion coefficient. Project: simulate liquid argon at its triple point, check energy conservation, and compare the computed structure and dynamics with experiment.
---

Molecular dynamics (MD) simulates matter atom by atom: compute the forces on all atoms, move them a small time step according to Newton's laws, and repeat millions of times. From the trajectories come thermodynamic properties (temperature, pressure, energy), structure (how atoms arrange around each other) and dynamics (diffusion, viscosity). MD codes such as LAMMPS, GROMACS and DL_POLY run on the world's largest supercomputers, and several of them began in Fortran. This capstone builds a small but complete MD code, using what you learned about arrays (Modules 5–6), derived types (9), numerical integration (16), random numbers (18) and performance (22).

## 26.1 The model: Lennard-Jones argon

Noble-gas atoms interact through the **Lennard-Jones** potential

V(r) = 4ε[(σ/r)¹² − (σ/r)⁶],

a steep repulsion at short range (overlapping electron clouds) and a van der Waals attraction ∝ r⁻⁶. For argon, ε/k_B = 119.8 K and σ = 3.405 Å. MD codes work in **reduced units**: lengths in σ, energies in ε, masses in the atomic mass m, so time is in units of τ = σ√(m/ε) ≈ 2.16 ps for argon, temperature in ε/k_B, and the potential becomes simply 4(r⁻¹² − r⁻⁶). The triple point of argon is at T* ≈ 0.7, density ρ* ≈ 0.85.

The potential is **truncated** at r_c = 2.5 (beyond which it's only −0.016) and **shifted** so it reaches zero continuously: V_s(r) = V(r) − V(r_c) for r < r_c. This keeps energy conservation clean while saving most of the work (Module 22's cell lists exploit the cutoff).

## 26.2 Periodic boundaries and initial conditions

A simulation of a few hundred atoms has most of them near a surface. **Periodic boundary conditions** remove the surfaces: the box of side L is surrounded by infinitely many copies of itself, an atom leaving through one face re-enters through the opposite one, and each pair interacts through the **nearest image**: d ← d − L·anint(d/L) (valid when r_c ≤ L/2).

**Positions.** Starting from random positions would create overlapping atoms with enormous forces. Instead, place atoms on a **face-centred cubic** (fcc) lattice, argon's crystal structure: n³ cubic unit cells of side a, each with 4 atoms at (0,0,0), (½,½,0), (½,0,½), (0,½,½)·a, for N = 4n³ atoms at density ρ = 4/a³. At liquid temperatures the crystal melts within a few hundred steps.

**Velocities.** Draw each velocity component from a Gaussian (Module 18's Box–Muller), subtract the mean so the **total momentum is zero** (otherwise the whole system drifts), then rescale so the kinetic temperature equals the target exactly: T = Σmv²/(3(N − 1)k_B), with N − 1 because fixing the total momentum removes three degrees of freedom.

:::exercise An fcc starting lattice
In a module `lattice`, write `subroutine fcc_lattice(ncell, density, x, box)` that returns, in `x(3, 4*ncell**3)`, the positions of an fcc lattice of `ncell³` cubic unit cells at the given number density (lattice constant a = (4/ρ)^(1/3)), and the box side `box = ncell·a`. Use the four basis positions (0,0,0), (½,½,0), (½,0,½), (0,½,½) in units of a, shifted by (¼,¼,¼)·a so no atom sits exactly on the box faces.

```fortran starter
module lattice
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine fcc_lattice(ncell, density, x, box)
        integer, intent(in) :: ncell
        real(dp), intent(in) :: density
        real(dp), intent(out) :: x(:, :), box
        box = ncell / density
        x = 0.0_dp
    end subroutine fcc_lattice
end module lattice
```

```fortran solution
module lattice
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine fcc_lattice(ncell, density, x, box)
        integer, intent(in) :: ncell
        real(dp), intent(in) :: density
        real(dp), intent(out) :: x(:, :), box
        real(dp), parameter :: basis(3, 4) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp, &
                                                       0.5_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp, 0.5_dp], [3, 4])
        real(dp) :: a
        integer :: i, j, k, b, n
        a = (4.0_dp / density)**(1.0_dp / 3.0_dp)
        box = ncell * a
        n = 0
        do k = 0, ncell - 1
            do j = 0, ncell - 1
                do i = 0, ncell - 1
                    do b = 1, 4
                        n = n + 1
                        x(:, n) = a * ([real(i, dp), real(j, dp), real(k, dp)] + basis(:, b) + 0.25_dp)
                    end do
                end do
            end do
        end do
    end subroutine fcc_lattice
end module lattice
```

```fortran tests
program test_lattice
    use lattice
    use check_mod
    implicit none
    real(dp) :: x(3, 108), box, d(3), dmin
    integer :: i, j
    call fcc_lattice(3, 0.8442_dp, x, box)
    call check_close('box side', box, 3.0_dp * (4.0_dp / 0.8442_dp)**(1.0_dp / 3.0_dp), 1.0e-12_dp)
    call check_close('density = N / L^3', 108 / box**3, 0.8442_dp, 1.0e-12_dp)
    call check('all atoms inside the box', all(x > 0.0_dp .and. x < box))
    dmin = huge(1.0_dp)
    do i = 1, 107
        do j = i + 1, 108
            d = x(:, i) - x(:, j)
            d = d - box * anint(d / box)
            dmin = min(dmin, norm2(d))
        end do
    end do
    call check_close('nearest-neighbour distance a / sqrt(2)', dmin, &
                     (4.0_dp / 0.8442_dp)**(1.0_dp / 3.0_dp) / sqrt(2.0_dp), 1.0e-12_dp)
    call check_done()
end program test_lattice
```

**Line by line.** Four nested loops visit every unit cell and every basis atom; the basis is a 3 × 4 constant array, one column per atom. Adding ¼ of a lattice constant to all coordinates keeps every atom strictly inside the box. The tests check the density, that all atoms are inside the box, and the nearest-neighbour distance, which in fcc is a/√2 (atoms at a face centre and a corner), computed with the minimum-image convention so that neighbours across the periodic boundary count too.
:::

## 26.3 Forces, energy and pressure

For each pair within the cutoff, with r⃗ = r⃗ᵢ − r⃗ⱼ (minimum image):

- the force on i is F⃗ᵢⱼ = 24(2r⁻¹⁴ − r⁻⁸) r⃗, and −F⃗ᵢⱼ on j (Newton's third law, half the pairs);
- the potential energy adds V(r) − V(r_c);
- the **virial** W adds r⃗·F⃗ᵢⱼ, which gives the **pressure** P = ρT + W/(3V).

Everything is expressed through r⁻² so no square roots are needed (Module 22).

:::quiz single
In reduced units the time unit for argon is τ = σ√(m/ε) ≈ 2.16 ps. A run of 10⁶ steps with Δt* = 0.005 covers how much physical time?
- [ ] About 2 ps
- [ ] About 0.5 ns
- [x] About 11 ns
- [ ] About 2 µs
> 10⁶ × 0.005 τ = 5000 τ ≈ 5000 × 2.16 ps ≈ 10.8 ns. Even a million steps reach only nanoseconds, which is why slow processes (crystallisation, protein folding) need special techniques.
:::

## 26.4 Integration and thermostats

**Velocity Verlet** (Modules 10 and 16) advances positions and velocities with one force evaluation per step and keeps the energy error bounded:

v ← v + (Δt/2)F;  r ← r + Δt v;  compute F(r);  v ← v + (Δt/2)F.

With Δt = 0.005 τ (about 10 fs for argon), the total energy is conserved to a few parts in 10⁴ over thousands of steps: the best single test of an MD code.

Plain Verlet samples the **microcanonical** (NVE) ensemble. To **equilibrate** at a target temperature, a **thermostat** adjusts the kinetic energy. The simplest, **velocity rescaling**, multiplies all velocities by √(T_target/T) every few steps; it's crude (it doesn't produce exact canonical fluctuations) but fine for bringing the system to temperature before switching it off for NVE production runs. Production NVT runs use Nosé–Hoover chains, Langevin dynamics or the Bussi stochastic rescaling thermostat.

:::exercise Maxwell–Boltzmann velocities at an exact temperature
In a module `velocities`, write `subroutine init_velocities(v, temperature)` for `v(3, n)` (unit masses): draw every component from a standard normal distribution (Box–Muller from `random_number`), subtract the mean velocity so the total momentum is exactly zero, then scale all velocities so that the kinetic temperature T = Σ|v|²/(3(n − 1)) equals `temperature`. Also write the function `kinetic_temperature(v)`.

```fortran starter
module velocities
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine init_velocities(v, temperature)
        real(dp), intent(out) :: v(:, :)
        real(dp), intent(in) :: temperature
        call random_number(v)
        v = v * temperature
    end subroutine init_velocities

    pure real(dp) function kinetic_temperature(v)
        real(dp), intent(in) :: v(:, :)
        kinetic_temperature = sum(v**2) / size(v)
    end function kinetic_temperature
end module velocities
```

```fortran solution
module velocities
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine init_velocities(v, temperature)
        real(dp), intent(out) :: v(:, :)
        real(dp), intent(in) :: temperature
        real(dp) :: u1, u2, r
        real(dp), parameter :: pi = acos(-1.0_dp)
        integer :: i, d, n
        n = size(v, 2)
        do i = 1, n
            do d = 1, 3
                call random_number(u1)
                call random_number(u2)
                r = sqrt(-2.0_dp * log(1.0_dp - u1))
                v(d, i) = r * cos(2.0_dp * pi * u2)          ! one normal per draw is enough here
            end do
        end do
        do d = 1, 3
            v(d, :) = v(d, :) - sum(v(d, :)) / n             ! zero total momentum
        end do
        v = v * sqrt(temperature / kinetic_temperature(v))   ! exact target temperature
    end subroutine init_velocities

    pure real(dp) function kinetic_temperature(v)
        real(dp), intent(in) :: v(:, :)
        kinetic_temperature = sum(v**2) / (3.0_dp * (size(v, 2) - 1))
    end function kinetic_temperature
end module velocities
```

```fortran tests
program test_velocities
    use velocities
    use check_mod
    implicit none
    real(dp) :: v(3, 500), v4
    call random_init(repeatable=.true., image_distinct=.true.)
    call init_velocities(v, 1.5_dp)
    call check_close('temperature is exact', kinetic_temperature(v), 1.5_dp, 1.0e-12_dp)
    call check_close('total momentum is zero', sum(v, dim=2), [0.0_dp, 0.0_dp, 0.0_dp], 1.0e-11_dp)
    v4 = sum(v**4) / size(v) / (sum(v**2) / size(v))**2     ! kurtosis of a Gaussian is 3
    call check_close('components look Gaussian (kurtosis ~ 3)', v4, 3.0_dp, 0.4_dp)
    call check_done()
end program test_velocities
```

**Line by line.** Each velocity component comes from Box–Muller (Module 18); 1 − u avoids log(0). Subtracting the mean of each Cartesian component makes the total momentum zero to rounding error. The kinetic temperature divides by 3(N − 1), the number of degrees of freedom left after fixing the momentum, and the final scaling sets it exactly. The kurtosis test (⟨v⁴⟩/⟨v²⟩² = 3 for a Gaussian, 1.8 for the uniform distribution of the starter) checks the distribution's shape, with a tolerance generous enough for 1500 samples.
:::

## 26.5 Measuring structure and dynamics

**The radial distribution function** g(r) measures how the density of atoms varies with distance from an atom: g = 1 for an ideal gas, peaks at neighbour shells in liquids and solids. Histogram all pair distances r < L/2 into bins of width Δr, then normalise each bin by the number of pairs an ideal gas of the same density would have in that shell:

g(r) = (2 V / N²) · counts(r) / (4πr²Δr), more precisely with the exact shell volume (4π/3)((r + Δr)³ − r³).

**The mean-square displacement** ⟨|r⃗(t) − r⃗(0)|²⟩ grows like 6Dt in a liquid (Einstein relation), where D is the self-diffusion coefficient. It must be computed from **unwrapped** positions (not folded back into the box), so keep a copy of the positions that is never wrapped.

:::quiz multi
Which statements about this MD code are correct?
- [x] Starting from an fcc lattice avoids the huge forces of overlapping random positions
- [x] The minimum-image convention requires the cutoff to be at most half the box length
- [ ] Velocity rescaling produces exact canonical (NVT) fluctuations
- [x] Mean-square displacements must be computed from positions that are not wrapped back into the box
- [ ] With velocity Verlet the total energy drifts steadily, like RK4
> Velocity rescaling suppresses kinetic-energy fluctuations; it's fine for equilibration but not for sampling NVT. Verlet's energy error stays bounded (Module 16).
:::

## Challenge questions

**1.** After equilibration you switch off the thermostat and the temperature drifts from 0.72 to 0.75 within 1000 steps while the total energy stays constant. Is something wrong?

:::answer Answer
Probably not. With the thermostat off, the system evolves at constant total energy (NVE), and kinetic and potential energy exchange freely; if equilibration wasn't complete (the potential energy was still relaxing, e.g. the crystal still melting), the temperature settles at a different value. Constant total energy shows the integration is fine. Equilibrate longer, or rescale a few more times, and check that the potential energy has stopped drifting before starting production. A steady drift of the *total* energy would indicate a problem (time step too large, forces inconsistent with the energy, cutoff without shifting).
:::

**2.** Why must the cutoff r_c be at most L/2 when using the minimum-image convention?

:::answer Answer
The minimum-image convention takes, for each pair, only the nearest periodic image. If r_c > L/2, an atom could interact with two images of the same atom (one at distance d < L/2 and another at L − d < r_c), both of which should count, but the convention only finds one. The energy and forces would then be wrong and inconsistent. With r_c ≤ L/2, at most one image is within the cutoff, so the nearest image is the only one that matters.
:::

**3.** How would you estimate the statistical error of the average pressure from a 50 000-step run?

:::answer Answer
Successive values are strongly correlated (the pressure decorrelates over hundreds of steps), so the naive standard error σ/√N underestimates the uncertainty. Use block averaging (Module 18): split the run into, say, 10–20 blocks, each much longer than the correlation time, compute the mean pressure in each block, and use the standard deviation of the block means divided by √(number of blocks). Check that the estimate stops growing as the block length increases; if it doesn't plateau, the run is too short.
:::

## Module project: liquid argon

**Goal.** Simulate 256 argon atoms (fcc, 4 × 4 × 4 cells) at ρ* = 0.8442, T* = 0.722, close to argon's triple point (Rahman's classic 1964 simulation used 864 atoms near these conditions):

1. equilibrate for 600 steps with velocity rescaling every 10 steps;
2. run 2000 NVE steps, recording total energy, temperature and pressure;
3. accumulate g(r) and the mean-square displacement;
4. report the energy drift, the averages, the position and height of the first peak of g(r), and the diffusion coefficient in reduced units and in cm²/s.

:::answer Full solution with line-by-line explanation
```fortran fast
module md
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: rc = 2.5_dp, rc2 = rc * rc, pi = acos(-1.0_dp)
    real(dp), parameter :: ecut = 4.0_dp * (rc**(-12) - rc**(-6))      ! V(rc), for the shift

    type :: system_t
        integer :: n
        real(dp) :: box
        real(dp), allocatable :: x(:, :), v(:, :), f(:, :), x_unwrapped(:, :)
        real(dp) :: epot = 0.0_dp, virial = 0.0_dp
    end type system_t

contains

    subroutine compute_forces(s)
        type(system_t), intent(inout) :: s
        real(dp) :: d(3), r2, ir2, ir6, ff, inv_box
        integer :: i, j
        inv_box = 1.0_dp / s%box
        s%f = 0.0_dp
        s%epot = 0.0_dp
        s%virial = 0.0_dp
        do i = 1, s%n - 1
            do j = i + 1, s%n
                d = s%x(:, i) - s%x(:, j)
                d = d - s%box * anint(d * inv_box)                ! minimum image
                r2 = d(1)**2 + d(2)**2 + d(3)**2
                if (r2 < rc2) then
                    ir2 = 1.0_dp / r2
                    ir6 = ir2 * ir2 * ir2
                    ff = 24.0_dp * ir2 * ir6 * (2.0_dp * ir6 - 1.0_dp)   ! |F| / r
                    s%f(:, i) = s%f(:, i) + ff * d
                    s%f(:, j) = s%f(:, j) - ff * d
                    s%epot = s%epot + 4.0_dp * ir6 * (ir6 - 1.0_dp) - ecut
                    s%virial = s%virial + ff * r2                      ! r . F
                end if
            end do
        end do
    end subroutine compute_forces

    subroutine verlet_step(s, dt)
        type(system_t), intent(inout) :: s
        real(dp), intent(in) :: dt
        s%v = s%v + 0.5_dp * dt * s%f
        s%x = s%x + dt * s%v
        s%x_unwrapped = s%x_unwrapped + dt * s%v
        s%x = s%x - s%box * floor(s%x / s%box)                       ! wrap back into [0, box)
        call compute_forces(s)
        s%v = s%v + 0.5_dp * dt * s%f
    end subroutine verlet_step

    pure real(dp) function temperature(s)
        type(system_t), intent(in) :: s
        temperature = sum(s%v**2) / (3.0_dp * (s%n - 1))
    end function temperature

    pure real(dp) function pressure(s)
        type(system_t), intent(in) :: s
        real(dp) :: vol
        vol = s%box**3
        pressure = (s%n * temperature(s) + s%virial / 3.0_dp) / vol
    end function pressure

    subroutine accumulate_gr(s, hist, dr)
        type(system_t), intent(in) :: s
        real(dp), intent(inout) :: hist(:)
        real(dp), intent(in) :: dr
        real(dp) :: d(3), r
        integer :: i, j, k
        do i = 1, s%n - 1
            do j = i + 1, s%n
                d = s%x(:, i) - s%x(:, j)
                d = d - s%box * anint(d / s%box)
                r = norm2(d)
                k = int(r / dr) + 1
                if (k <= size(hist)) hist(k) = hist(k) + 2.0_dp         ! count the pair for both atoms
            end do
        end do
    end subroutine accumulate_gr
end module md

program liquid_argon
    use md
    implicit none
    integer, parameter :: ncell = 4, n_equil = 600, n_prod = 2000, n_bins = 80
    real(dp), parameter :: density = 0.8442_dp, t_target = 0.722_dp, dt = 0.005_dp
    real(dp), parameter :: basis(3, 4) = reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp, &
                                                   0.5_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp, 0.5_dp], [3, 4])
    type(system_t) :: s
    real(dp) :: a, e0, e, e_min, e_max, t_sum, p_sum, hist(n_bins), dr, r, shell, g, g_peak, r_peak
    real(dp) :: u1, u2, msd, d_coeff, x0_msd(3, 4 * ncell**3), msd_half
    integer :: i, k, ix, iy, iz, ib, step

    ! --- fcc lattice (exercise 1) and Maxwell-Boltzmann velocities (exercise 2)
    s%n = 4 * ncell**3
    a = (4.0_dp / density)**(1.0_dp / 3.0_dp)
    s%box = ncell * a
    allocate (s%x(3, s%n), s%v(3, s%n), s%f(3, s%n), s%x_unwrapped(3, s%n))
    i = 0
    do iz = 0, ncell - 1
        do iy = 0, ncell - 1
            do ix = 0, ncell - 1
                do ib = 1, 4
                    i = i + 1
                    s%x(:, i) = a * ([real(ix, dp), real(iy, dp), real(iz, dp)] + basis(:, ib) + 0.25_dp)
                end do
            end do
        end do
    end do
    call random_init(repeatable=.true., image_distinct=.true.)
    do i = 1, s%n
        do k = 1, 3
            call random_number(u1)
            call random_number(u2)
            s%v(k, i) = sqrt(-2.0_dp * log(1.0_dp - u1)) * cos(2.0_dp * pi * u2)
        end do
    end do
    do k = 1, 3
        s%v(k, :) = s%v(k, :) - sum(s%v(k, :)) / s%n
    end do
    s%v = s%v * sqrt(t_target / temperature(s))
    s%x_unwrapped = s%x
    call compute_forces(s)
    print '(a, i0, a, f7.4, a, f6.3, a, f8.4)', 'N = ', s%n, ', density ', density, &
          ', T* = ', t_target, ', box ', s%box

    ! --- equilibration with velocity rescaling
    do step = 1, n_equil
        call verlet_step(s, dt)
        if (mod(step, 10) == 0) s%v = s%v * sqrt(t_target / temperature(s))
    end do
    print '(a, f8.4, a, f8.4)', 'after equilibration: T = ', temperature(s), ', Epot/N = ', s%epot / s%n

    ! --- NVE production run
    e0 = (0.5_dp * sum(s%v**2) + s%epot) / s%n
    e_min = e0
    e_max = e0
    t_sum = 0.0_dp
    p_sum = 0.0_dp
    hist = 0.0_dp
    dr = 0.5_dp * s%box / n_bins
    s%x_unwrapped = s%x
    x0_msd = s%x_unwrapped
    msd_half = 0.0_dp
    do step = 1, n_prod
        call verlet_step(s, dt)
        e = (0.5_dp * sum(s%v**2) + s%epot) / s%n
        e_min = min(e_min, e)
        e_max = max(e_max, e)
        t_sum = t_sum + temperature(s)
        p_sum = p_sum + pressure(s)
        if (mod(step, 10) == 0) call accumulate_gr(s, hist, dr)
        if (step == n_prod / 2) msd_half = sum((s%x_unwrapped - x0_msd)**2) / s%n
    end do
    msd = sum((s%x_unwrapped - x0_msd)**2) / s%n

    print '(/, a)', 'NVE run:'
    print '(a, f10.5, a, es9.2)', '  total energy per atom ', e0, ',  max fluctuation ', (e_max - e_min) / abs(e0)
    print '(a, f8.4, a, f8.4)', '  <T> = ', t_sum / n_prod, ',   <P> = ', p_sum / n_prod

    ! --- g(r): normalise by the ideal-gas count in each shell
    g_peak = 0.0_dp
    r_peak = 0.0_dp
    do k = 1, n_bins
        r = (k - 1) * dr
        shell = 4.0_dp / 3.0_dp * pi * ((r + dr)**3 - r**3)
        g = hist(k) / (n_prod / 10) / s%n / (density * shell)
        if (g > g_peak) then
            g_peak = g
            r_peak = r + 0.5_dp * dr
        end if
    end do
    print '(a, f6.3, a, f6.3, a)', '  first peak of g(r): r = ', r_peak, ' sigma, height ', g_peak, &
          '   (experiment: r = 1.09 sigma, height ~3)'

    ! --- diffusion from the slope of the MSD between the middle and the end of the run
    d_coeff = (msd - msd_half) / (6.0_dp * (n_prod / 2) * dt)
    print '(a, f7.4, a, f7.4)', '  MSD at end = ', msd, ' sigma^2,  D* = ', d_coeff
    print '(a, es10.3, a)', '  D = ', d_coeff * (3.405e-8_dp)**2 / 2.156e-12_dp, ' cm^2/s   (experiment ~2.4e-5)'
end program liquid_argon
```

**Structure.** A `system_t` derived type keeps all the state together: positions (wrapped into the box), unwrapped positions for the mean-square displacement, velocities, forces, and the potential energy and virial from the last force evaluation. Arrays are `x(3, n)`, so the three coordinates of an atom are contiguous, which suits the per-pair operations.

**Forces.** Each unordered pair is visited once; with r⁻² and r⁻⁶ the force factor is 24r⁻²r⁻⁶(2r⁻⁶ − 1), and the shifted energy subtracts V(r_c). The virial accumulates r⃗·F⃗ = (|F|/r)·r². At N = 256 the O(N²) loop is fine (the box, 6.7σ, is just over twice the cutoff, as the minimum image requires); for larger systems use cell lists (Module 22).

**Verlet and wrapping.** After each drift, positions are folded back into [0, L) with `floor` (the image of an atom doesn't matter for forces, which use the minimum image anyway); the unwrapped copy accumulates the true displacement.

**Results.** The total energy per atom stays constant to about 2 parts in 10⁴ over 2000 steps (a bounded fluctuation, no drift), the strongest correctness check. ⟨T⟩ stays close to the target, 0.73, and the pressure is about 1 in reduced units (the truncated and shifted potential lacks the attractive tail beyond r_c, which would lower it; codes add analytic tail corrections). The first peak of g(r) appears at r ≈ 1.07σ (one 0.04σ bin from the experimental 1.09σ) with height about 3, as in X-ray and neutron scattering on liquid argon, followed by weaker shells: short-range order without long-range order, the signature of a liquid. The mean-square displacement grows linearly once atoms escape the cages formed by their neighbours; its slope gives D* ≈ 0.03, i.e. about 1.8 × 10⁻⁵ cm²/s, within 25% of argon's measured 2.4 × 10⁻⁵ cm²/s near this temperature. A 2000-step run of 256 atoms gives D only roughly; longer runs, more atoms and averaging over many time origins sharpen it.

**Extensions.** Add cell lists and run 4000–32 000 atoms; replace velocity rescaling by a Langevin or Bussi thermostat and check the kinetic-energy fluctuations against the canonical prediction; compute the velocity autocorrelation function and get D from its integral (Green–Kubo) as an independent check; heat the system slowly from T* = 0.5 to 1.5 and watch g(r) and D change through melting; parallelise the force loop with OpenMP (Module 23) using a reduction on the force array.
:::
