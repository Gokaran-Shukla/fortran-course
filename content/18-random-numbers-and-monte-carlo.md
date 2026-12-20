---
title: Random Numbers and Monte Carlo
part: Part III · I/O and Numerical Methods
focus: ★★★ Core
time: 8 h
summary: Pseudo-random number generators and what makes one good; random_number, random_seed and random_init, and reproducible runs; writing your own generator (SplitMix64 and xoshiro-style bit mixing with ishft and ieor); turning uniform numbers into other distributions by inversion, Box–Muller and rejection; Monte Carlo integration and its 1/√N error, independent of dimension; variance reduction by importance sampling; Markov chains and the Metropolis algorithm; equilibration, autocorrelation and error bars by blocking. Project: the 2-D Ising model by Metropolis Monte Carlo, measuring energy, magnetisation, specific heat and susceptibility across the phase transition and comparing with Onsager's exact critical temperature.
---

Monte Carlo methods use random sampling to compute things that are hard to compute directly: integrals in hundreds of dimensions, thermodynamic averages over astronomically many configurations, the transport of particles through matter, the risk in a financial portfolio. They're simple to write, easy to parallelise, and their accuracy can be estimated from the data themselves. This module covers the random numbers they rest on and the core algorithms.

## 18.1 Pseudo-random numbers

Computers generate **pseudo-random** numbers: a deterministic sequence that looks random. A good generator has a long period (far longer than any run), passes stringent statistical test suites (TestU01's BigCrush, PractRand), is fast, and can be **seeded** to make runs reproducible. Modern generators include the xoshiro/xoroshiro family, PCG and the Mersenne Twister; the old linear congruential generators (like C's `rand`) have short periods and visible correlations and should not be used for science.

Fortran's intrinsics:

```fortran
program intrinsic_random
    implicit none
    real :: u(5), mean
    real, allocatable :: big(:)
    integer :: n
    integer, allocatable :: seed(:)

    call random_init(repeatable=.true., image_distinct=.true.)   ! Fortran 2018: same sequence every run
    call random_number(u)                                       ! uniform in [0, 1)
    print '(a, 5f9.5)', 'five uniforms:      ', u

    call random_seed(size=n)                                    ! the seed is an integer array of
    allocate (seed(n))                                          ! compiler-dependent size
    seed = 12345
    call random_seed(put=seed)                                  ! set it explicitly...
    call random_number(u)
    print '(a, 5f9.5)', 'after put=12345:    ', u
    call random_seed(put=seed)                                  ! ...and the same seed repeats the sequence
    call random_number(u)
    print '(a, 5f9.5)', 'same seed again:    ', u

    allocate (big(1000000))
    call random_number(big)
    mean = sum(big) / size(big)
    print '(a, f8.5, a, f8.5)', 'mean of 10^6 values: ', mean, '   variance: ', &
          sum((big - mean)**2) / size(big)
end program intrinsic_random
```

The mean is 1/2 and the variance 1/12 ≈ 0.0833. Caveats:

- The algorithm behind `random_number` is compiler-dependent (gfortran uses xoshiro256**), so the same seed gives different numbers with different compilers. For results that must be reproducible everywhere, use your own generator.
- `random_init(repeatable=.false., …)` seeds from the system, giving different runs each time; `repeatable=.true.` gives the same sequence every run. Without either call, the default behaviour is processor-dependent.
- In parallel programs each thread or process needs its **own independent stream** (`image_distinct=.true.` for coarray images); sharing one generator between OpenMP threads is both slow and wrong (Module 23).

## 18.2 Writing your own generator

Fortran has no unsigned integers, but bit manipulation intrinsics (`ishft`, `ieor`, `iand`, `ishftc`) work on the bit patterns of signed integers, which is enough to implement modern generators. **SplitMix64** is a tiny, high-quality 64-bit generator, often used to seed others:

```fortran
module splitmix
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    implicit none
    private
    public :: splitmix_t, dp
    type :: splitmix_t
        integer(int64) :: state = 0
    contains
        procedure :: next_int, next_real
    end type splitmix_t
    integer(int64), parameter :: golden = int(z'9E3779B97F4A7C15', int64)
    integer(int64), parameter :: m1 = int(z'BF58476D1CE4E5B9', int64)
    integer(int64), parameter :: m2 = int(z'94D049BB133111EB', int64)
contains
    integer(int64) function next_int(self) result(z)
        class(splitmix_t), intent(inout) :: self
        self%state = wrap_add(self%state, golden)
        z = self%state
        z = wrap_mul(ieor(z, ishft(z, -30)), m1)
        z = wrap_mul(ieor(z, ishft(z, -27)), m2)
        z = ieor(z, ishft(z, -31))
    end function next_int

    real(dp) function next_real(self)                   ! uniform in [0, 1), from the top 53 bits
        class(splitmix_t), intent(inout) :: self
        next_real = real(ishft(self%next_int(), -11), dp) * 2.0_dp**(-53)
    end function next_real

    !> Addition and multiplication modulo 2^64, done on 32-bit (and 16-bit) pieces so that
    !> no signed integer overflow ever happens: the standard doesn't allow overflow.
    pure integer(int64) function wrap_add(a, b)
        integer(int64), intent(in) :: a, b
        integer(int64), parameter :: m32 = int(z'FFFFFFFF', int64)
        integer(int64) :: lo, hi
        lo = iand(a, m32) + iand(b, m32)                              ! < 2^33
        hi = iand(ishft(a, -32) + ishft(b, -32) + ishft(lo, -32), m32)
        wrap_add = ior(ishft(hi, 32), iand(lo, m32))
    end function wrap_add

    pure integer(int64) function mul32(x, y)          ! x, y < 2^32: the full 64-bit product
        integer(int64), intent(in) :: x, y
        integer(int64), parameter :: m16 = int(z'FFFF', int64)
        integer(int64) :: x0, x1, y0, y1
        x0 = iand(x, m16)
        x1 = ishft(x, -16)
        y0 = iand(y, m16)
        y1 = ishft(y, -16)                            ! every product below is < 2^32
        mul32 = wrap_add(wrap_add(ishft(x1 * y1, 32), ishft(x1 * y0 + x0 * y1, 16)), x0 * y0)
    end function mul32

    pure integer(int64) function wrap_mul(a, b)
        integer(int64), intent(in) :: a, b
        integer(int64), parameter :: m32 = int(z'FFFFFFFF', int64)
        integer(int64) :: al, ah, bl, bh, cross
        al = iand(a, m32)
        ah = ishft(a, -32)                            ! logical shift: always non-negative
        bl = iand(b, m32)
        bh = ishft(b, -32)
        cross = iand(iand(mul32(ah, bl), m32) + iand(mul32(al, bh), m32), m32)   ! low 32 bits only
        wrap_mul = wrap_add(mul32(al, bl), ishft(cross, 32))
    end function wrap_mul
end module splitmix

program splitmix_demo
    use splitmix
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    type(splitmix_t) :: rng
    integer :: i
    real(dp) :: s
    rng%state = 1234567_int64
    print '(a)', 'first three 64-bit outputs for seed 1234567 (reference: 6457827717110365317,'
    print '(a)', '                3203168211198807973, 9817491932198370423 as unsigned)'
    do i = 1, 3
        print '(z17)', rng%next_int()
    end do
    s = 0.0_dp
    do i = 1, 1000000
        s = s + rng%next_real()
    end do
    print '(a, f9.6)', 'mean of 10^6 uniforms: ', s / 1.0e6_dp
end program splitmix_demo
```

The arithmetic helpers look laborious, and they are: the generator needs addition and multiplication modulo 2⁶⁴, which in C is just `+` and `*` on `uint64_t`, but Fortran has no unsigned integers and its standard forbids signed overflow (gfortran's `-ftrapv` would catch it). Splitting the numbers into 32- and 16-bit pieces keeps every intermediate value below 2⁶³; `ishft` is a *logical* shift, so `ishft(a, -32)` is always the non-negative upper half, and shifting a value left with `ishft` is a bit operation, not arithmetic, so it can't overflow. In practice many codes simply rely on wrap-around (gfortran's `-fwrapv` makes it defined behaviour) or call a C generator through C interoperability (Module 20). The hexadecimal output (format `z17`) shows the raw bits, which can be compared with any reference implementation.

## 18.3 Other distributions

- **Inversion**: if U is uniform on (0, 1) and F is a cumulative distribution function, X = F⁻¹(U) has distribution F. For the exponential distribution with rate λ, X = −log(1 − U)/λ.
- **Box–Muller**: two independent uniforms U₁, U₂ give two independent standard normal variables √(−2 log U₁) cos(2πU₂) and √(−2 log U₁) sin(2πU₂).
- **Rejection**: to sample a density f bounded by c·g, where g is easy to sample: draw X from g and U uniform; accept X if U·c·g(X) < f(X), otherwise try again. The acceptance rate is 1/c.

:::exercise Normal and exponential samplers
In a module `samplers`, write:

- `subroutine normal_pair(z1, z2)`: two independent standard normal numbers by Box–Muller, using `random_number` (guard against log(0): since `random_number` returns values in [0, 1), use 1 − U, which is in (0, 1]);
- `real(dp) function exponential(rate)`: an exponentially distributed number with the given rate, by inversion.

The tests draw 200 000 samples and check the sample moments against theory within statistical tolerance.

```fortran starter
module samplers
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine normal_pair(z1, z2)
        real(dp), intent(out) :: z1, z2
        call random_number(z1)
        call random_number(z2)
    end subroutine normal_pair

    real(dp) function exponential(rate)
        real(dp), intent(in) :: rate
        call random_number(exponential)
        exponential = exponential * rate
    end function exponential
end module samplers
```

```fortran solution
module samplers
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
contains
    subroutine normal_pair(z1, z2)
        real(dp), intent(out) :: z1, z2
        real(dp) :: u1, u2, r
        call random_number(u1)
        call random_number(u2)
        r = sqrt(-2.0_dp * log(1.0_dp - u1))        ! 1 - u1 is in (0, 1]: log is finite
        z1 = r * cos(2.0_dp * pi * u2)
        z2 = r * sin(2.0_dp * pi * u2)
    end subroutine normal_pair

    real(dp) function exponential(rate)
        real(dp), intent(in) :: rate
        real(dp) :: u
        call random_number(u)
        exponential = -log(1.0_dp - u) / rate        ! inverse of F(x) = 1 - exp(-rate x)
    end function exponential
end module samplers
```

```fortran tests
program test_samplers
    use samplers
    use check_mod
    implicit none
    integer, parameter :: n = 200000
    real(dp) :: z(n), e(n)
    integer :: i
    call random_init(repeatable=.true., image_distinct=.true.)
    do i = 1, n, 2
        call normal_pair(z(i), z(i + 1))
    end do
    do i = 1, n
        e(i) = exponential(2.0_dp)
    end do
    call check_close('normal mean ~ 0', sum(z) / n, 0.0_dp, 0.01_dp)
    call check_close('normal variance ~ 1', sum(z**2) / n, 1.0_dp, 0.02_dp)
    call check_close('normal 4th moment ~ 3', sum(z**4) / n, 3.0_dp, 0.1_dp)
    call check_close('fraction within 1 sigma ~ 0.6827', count(abs(z) < 1.0_dp) / real(n, dp), 0.6827_dp, 0.01_dp)
    call check_close('exponential mean ~ 1/rate', sum(e) / n, 0.5_dp, 0.01_dp)
    call check('exponential values are positive', all(e >= 0.0_dp))
    call check_done()
end program test_samplers
```

**Line by line.** Box–Muller maps a uniform point in the unit square to a point in the plane whose radius R = √(−2 log U₁) has the distribution of the distance of a 2-D standard normal point from the origin, and whose angle 2πU₂ is uniform; the Cartesian coordinates are then two independent normals. `random_number` can return exactly 0, so `log(u)` could be −∞; using 1 − u avoids that. The tolerances in the tests are a few standard errors: for n = 2 × 10⁵ the sample mean of a standard normal has standard deviation 1/√n ≈ 0.002, and a test at 0.01 fails essentially never by chance.
:::

## 18.4 Monte Carlo integration

To estimate I = ∫ f(x) dx over a region of volume V, draw N uniform points and average: I ≈ V · (1/N) Σ f(xᵢ). The error is a **statistical** one, σ_f V/√N, where σ_f is the standard deviation of f: it shrinks like **1/√N regardless of the dimension**. A grid-based rule with N points in d dimensions has error N^(−p/d), which collapses as d grows: in 10 dimensions, Simpson's rule with 10¹⁰ points has an effective step of 0.1, while Monte Carlo already gives 5 digits.

```fortran
program mc_sphere_volume
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), allocatable :: x(:)
    real(dp) :: estimate, exact, p
    integer :: d, i, inside, n
    call random_init(repeatable=.true., image_distinct=.true.)
    n = 1000000
    print '(a)', '  d   MC estimate    exact        error    1-sigma estimate'
    do d = 2, 12, 2
        allocate (x(d))
        inside = 0
        do i = 1, n
            call random_number(x)
            if (sum((2.0_dp * x - 1.0_dp)**2) < 1.0_dp) inside = inside + 1   ! point in [-1,1]^d
        end do
        p = real(inside, dp) / n
        estimate = 2.0_dp**d * p
        exact = pi**(d / 2) / gamma(d / 2.0_dp + 1.0_dp)                    ! volume of the unit d-ball
        print '(i3, 2f13.6, es12.2, es15.2)', d, estimate, exact, abs(estimate - exact), &
              2.0_dp**d * sqrt(p * (1.0_dp - p) / n)
        deallocate (x)
    end do
end program mc_sphere_volume
```

The last column estimates the error from the data alone (the binomial standard deviation √(p(1 − p)/N)), and the actual errors are of that size. As d grows, the ball fills a vanishing fraction of the cube, p shrinks, and the *relative* error grows: the sampling becomes inefficient. That's the motivation for **importance sampling**: draw points from a density g that resembles |f| and average f/g; if g ∝ |f| the variance vanishes.

:::quiz single
A Monte Carlo estimate with 10⁶ samples has a statistical error of 0.004. Roughly how many samples are needed for an error of 0.001?
- [ ] 2 × 10⁶
- [ ] 4 × 10⁶
- [x] 1.6 × 10⁷
- [ ] 10⁹
> The error scales like 1/√N, so dividing it by 4 needs 4² = 16 times as many samples.
:::

## 18.5 Markov chain Monte Carlo and Metropolis

In statistical mechanics we need averages over the Boltzmann distribution, P(s) ∝ e^(−E(s)/kT), over configurations s of enormous systems. Sampling P directly is impossible, but the **Metropolis algorithm** generates a **Markov chain** whose states are distributed according to P:

1. propose a small random change s → s′ (move one particle, flip one spin);
2. compute ΔE = E(s′) − E(s);
3. accept with probability min(1, e^(−ΔE/kT)), otherwise keep s (and count it again).

The rule satisfies **detailed balance**, P(s)T(s→s′) = P(s′)T(s′→s), which guarantees P is the stationary distribution, and it only needs energy *differences*, never the normalisation Σe^(−E/kT). Practical points:

- **Equilibration**: discard the early part of the chain, before it has forgotten its starting state.
- **Autocorrelation**: consecutive states are correlated, so N steps contain fewer than N independent samples. Naive error bars are too small.
- **Blocking**: average the data in blocks long compared with the correlation time, then use the scatter of block averages for the error bar.
- **Step size**: tune the proposal so that a reasonable fraction (often 30–50% for continuous moves) is accepted.

:::exercise Metropolis sampling of a harmonic oscillator
Sample the classical Boltzmann distribution P(x) ∝ exp(−x²/(2T)) of a harmonic oscillator (V = x²/2, k_B = 1) with the Metropolis algorithm. Write `subroutine metropolis_1d(temperature, step, n_steps, x2_mean, acceptance)` in a module `mc1d`: start at x = 0, propose x′ = x + step·(2U − 1), accept with probability min(1, e^(−ΔV/T)), and accumulate x² over all steps after discarding the first 1000. Return the mean of x² (which should approach T, by equipartition) and the fraction of accepted moves.

```fortran starter
module mc1d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine metropolis_1d(temperature, step, n_steps, x2_mean, acceptance)
        real(dp), intent(in) :: temperature, step
        integer, intent(in) :: n_steps
        real(dp), intent(out) :: x2_mean, acceptance
        x2_mean = temperature * step * n_steps
        acceptance = 0.0_dp
    end subroutine metropolis_1d
end module mc1d
```

```fortran solution
module mc1d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine metropolis_1d(temperature, step, n_steps, x2_mean, acceptance)
        real(dp), intent(in) :: temperature, step
        integer, intent(in) :: n_steps
        real(dp), intent(out) :: x2_mean, acceptance
        integer, parameter :: n_equil = 1000
        real(dp) :: x, x_new, u, du
        integer :: i, n_acc
        x = 0.0_dp
        n_acc = 0
        x2_mean = 0.0_dp
        do i = 1, n_equil + n_steps
            call random_number(u)
            x_new = x + step * (2.0_dp * u - 1.0_dp)
            du = 0.5_dp * (x_new**2 - x**2)              ! energy change
            call random_number(u)
            if (du <= 0.0_dp .or. u < exp(-du / temperature)) then
                x = x_new
                if (i > n_equil) n_acc = n_acc + 1
            end if
            if (i > n_equil) x2_mean = x2_mean + x**2    ! count the current state, accepted or not
        end do
        x2_mean = x2_mean / n_steps
        acceptance = real(n_acc, dp) / n_steps
    end subroutine metropolis_1d
end module mc1d
```

```fortran tests
program test_mc1d
    use mc1d
    use check_mod
    implicit none
    real(dp) :: x2, acc, x2b, accb
    call random_init(repeatable=.true., image_distinct=.true.)
    call metropolis_1d(2.0_dp, 3.0_dp, 400000, x2, acc)
    call check_close('<x^2> = T = 2 (equipartition)', x2, 2.0_dp, 0.1_dp)
    call check('acceptance between 0.3 and 0.8', acc > 0.3_dp .and. acc < 0.8_dp)
    call metropolis_1d(0.5_dp, 1.5_dp, 400000, x2b, accb)
    call check_close('<x^2> = T = 0.5', x2b, 0.5_dp, 0.03_dp)
    call metropolis_1d(2.0_dp, 0.05_dp, 400000, x2, acc)
    call check('tiny steps: almost always accepted', acc > 0.98_dp)
    call check_done()
end program test_mc1d
```

**Line by line.** Moves that lower the energy are always accepted (the `du <= 0` branch also avoids evaluating `exp` needlessly); uphill moves are accepted with the Boltzmann probability. The crucial detail is the last `if`: the **current** state is counted after every proposal, whether or not the move was accepted; counting only accepted states biases the result. With a very small step almost every move is accepted, but the walker barely moves, so successive samples are highly correlated: the acceptance rate alone is not a measure of efficiency.
:::

:::quiz multi
Which statements about Monte Carlo methods are correct?
- [x] The statistical error of plain Monte Carlo integration decreases like 1/√N in any dimension
- [ ] Using the same seed in every process of a parallel run improves reproducibility at no cost
- [x] In the Metropolis algorithm, a rejected move means the old state is counted again
- [x] Error bars computed as if successive Markov-chain samples were independent are too small
- [ ] A higher acceptance rate always means a more efficient Metropolis simulation
> Identical seeds make every process generate the same numbers, so the samples aren't independent at all. Very high acceptance usually means tiny steps and slowly decorrelating samples.
:::

## Challenge questions

**1.** A student runs a Monte Carlo simulation with 4 OpenMP threads that all call `random_number`, and gets a different answer every run, even with a fixed seed. Why, and how should it be done?

:::answer Answer
With a single shared generator state, the threads' calls interleave in an order that depends on timing, so each thread gets a different subsequence every run (and, depending on the implementation, the shared state may be protected by a lock, which serialises the threads, or not protected, which can corrupt it). Reproducible parallel Monte Carlo gives each thread its own generator with its own state, seeded deterministically from a master seed and the thread number (e.g. with SplitMix64), or uses a generator with "jump" functions (xoshiro's `jump`) to split one long stream into non-overlapping sub-streams. gfortran's `random_number` keeps per-thread state when used with OpenMP, but its seeding across threads should still be controlled explicitly.
:::

**2.** To halve the error bar of a Monte Carlo estimate, how much longer must you run? What can you do instead?

:::answer Answer
Four times longer, since the error ∝ σ/√N. The alternative is to reduce σ, the variance per sample: importance sampling (sample where the integrand matters), control variates (subtract a correlated quantity with known mean), antithetic variates (pair x with a mirrored sample), stratified sampling, or quasi-random (low-discrepancy) sequences such as Sobol points, whose error falls nearly like 1/N for smooth integrands in moderate dimensions.
:::

**3.** In a Metropolis simulation of a liquid, the acceptance rate is 95% and the energy converges extremely slowly. What's wrong?

:::answer Answer
The trial moves are much too small: almost every move is accepted because it hardly changes the configuration, so the chain explores phase space very slowly and successive configurations are strongly correlated. Increase the maximum displacement until the acceptance rate is in the range of roughly 30–50%, and judge efficiency by the autocorrelation time of the quantities of interest (or the error bar obtained per CPU hour), not by the acceptance rate.
:::

## Module project: the 2-D Ising model

**Goal.** Spins sᵢ = ±1 on an L × L square lattice with periodic boundaries have energy E = −J Σ⟨ij⟩ sᵢ sⱼ (nearest neighbours, J = 1, k_B = 1). Onsager solved this model exactly: it has a ferromagnetic phase transition at T_c = 2/ln(1 + √2) ≈ 2.269. Simulate it with single-spin-flip Metropolis Monte Carlo:

1. sweep through the lattice, flipping each spin with probability min(1, e^(−ΔE/T)), using a precomputed table of the only two positive values of ΔE (4 and 8);
2. for temperatures from 1.5 to 3.5, equilibrate, then measure ⟨E⟩, ⟨|M|⟩, the specific heat C = (⟨E²⟩ − ⟨E⟩²)/(N T²) and the susceptibility χ = (⟨M²⟩ − ⟨|M|⟩²)/(N T), all per spin;
3. estimate error bars on ⟨|M|⟩ by blocking;
4. locate the peak of C and χ and compare with T_c.

:::answer Full solution with line-by-line explanation
```fortran fast
module ising
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    !> One Metropolis sweep (L*L attempted flips, sites in order). Returns the number of flips.
    integer function sweep(s, boltz) result(n_flip)
        integer, intent(inout) :: s(:, :)
        real(dp), intent(in) :: boltz(4:8)                  ! boltz(4) = e^(-4/T), boltz(8) = e^(-8/T)
        integer :: l, i, j, de, nb
        real(dp) :: u
        l = size(s, 1)
        n_flip = 0
        do j = 1, l
            do i = 1, l
                nb = s(modulo(i, l) + 1, j) + s(modulo(i - 2, l) + 1, j) &
                   + s(i, modulo(j, l) + 1) + s(i, modulo(j - 2, l) + 1)
                de = 2 * s(i, j) * nb                         ! energy change if s(i,j) flips: -8..8
                if (de <= 0) then
                    s(i, j) = -s(i, j)
                    n_flip = n_flip + 1
                else
                    call random_number(u)
                    if (u < boltz(de)) then
                        s(i, j) = -s(i, j)
                        n_flip = n_flip + 1
                    end if
                end if
            end do
        end do
    end function sweep

    integer function total_energy(s) result(e)
        integer, intent(in) :: s(:, :)
        e = -sum(s * (cshift(s, 1, dim=1) + cshift(s, 1, dim=2)))   ! each bond counted once
    end function total_energy
end module ising

program ising_2d
    use ising
    implicit none
    integer, parameter :: l = 24, n_equil = 2000, n_measure = 10000, n_blocks = 20
    real(dp), parameter :: tc = 2.0_dp / log(1.0_dp + sqrt(2.0_dp))
    integer :: s(l, l), it, k, e, m, n_flip, b
    real(dp) :: temp, boltz(4:8), e_sum, e2_sum, m_sum, m2_sum, block(n_blocks), n_sites
    real(dp) :: e_avg, m_avg, c_heat, chi, m_err, c_best, t_c_peak, chi_best, t_chi_peak
    call random_init(repeatable=.true., image_distinct=.true.)
    n_sites = real(l * l, dp)
    s = 1                                                 ! start ordered, cooling from below T_c is easy
    c_best = 0.0_dp
    chi_best = 0.0_dp
    print '(a, i0, a, i0, a, f8.5)', 'L = ', l, ', ', n_measure, ' measurement sweeps, exact Tc = ', tc
    print '(a)', '   T      <E>/N     <|M|>/N  +- err     C/N       chi/N    acceptance'
    do it = 0, 20
        temp = 1.5_dp + 0.1_dp * it
        boltz = 0.0_dp
        boltz(4) = exp(-4.0_dp / temp)
        boltz(8) = exp(-8.0_dp / temp)
        do k = 1, n_equil                                 ! equilibrate at this temperature
            n_flip = sweep(s, boltz)
        end do
        e_sum = 0.0_dp
        e2_sum = 0.0_dp
        m_sum = 0.0_dp
        m2_sum = 0.0_dp
        block = 0.0_dp
        n_flip = 0
        do k = 1, n_measure
            n_flip = n_flip + sweep(s, boltz)
            e = total_energy(s)
            m = abs(sum(s))
            e_sum = e_sum + e
            e2_sum = e2_sum + real(e, dp)**2
            m_sum = m_sum + m
            m2_sum = m2_sum + real(m, dp)**2
            b = (k - 1) / (n_measure / n_blocks) + 1
            block(b) = block(b) + m
        end do
        e_avg = e_sum / n_measure
        m_avg = m_sum / n_measure
        c_heat = (e2_sum / n_measure - e_avg**2) / (n_sites * temp**2)
        chi = (m2_sum / n_measure - m_avg**2) / (n_sites * temp)
        block = block / (n_measure / n_blocks)            ! block averages of |M|
        m_err = sqrt(sum((block - m_avg)**2) / (n_blocks * (n_blocks - 1)))
        print '(f5.2, f10.4, f10.4, f8.4, 2f10.4, f10.3)', temp, e_avg / n_sites, m_avg / n_sites, &
              m_err / n_sites, c_heat, chi, n_flip / (n_sites * n_measure)
        if (c_heat > c_best) then
            c_best = c_heat
            t_c_peak = temp
        end if
        if (chi > chi_best) then
            chi_best = chi
            t_chi_peak = temp
        end if
    end do
    print '(/, a, f5.2, a, f5.2, a, f6.3)', 'specific heat peaks at T = ', t_c_peak, &
          ', susceptibility at T = ', t_chi_peak, ';  exact Tc = ', tc
end program ising_2d
```

**The Metropolis sweep.** Flipping spin sᵢ changes the energy by ΔE = 2J sᵢ Σ(neighbours), which can only be −8, −4, 0, 4 or 8. Flips with ΔE ≤ 0 are always accepted; for ΔE = 4 and 8 the acceptance probabilities are precomputed in `boltz`, so the inner loop never calls `exp`. Periodic boundaries use `modulo(i, l) + 1` for the right neighbour and `modulo(i - 2, l) + 1` for the left one. The sweep visits sites in memory order (column-major), which is cache-friendly; this "typewriter" order satisfies balance though not detailed balance, which is fine for sampling.

**Measurements.** The total energy uses whole-array `cshift`s to pair every spin with its right and upper neighbour, counting each bond once. The magnetisation is measured as |M|, because in a finite system the spontaneous magnetisation flips sign from time to time and ⟨M⟩ would average to zero. C and χ come from the fluctuation-dissipation relations: fluctuations of E and M are related to response functions.

**Error bars by blocking.** The 10 000 measurements are split into 20 blocks of 500 sweeps; if a block is much longer than the autocorrelation time, the block averages are nearly independent, and their standard error is honest. Near T_c the autocorrelation time grows dramatically (**critical slowing down**), and the error bars visibly increase there.

**Results.** Below T_c the system is ordered (|M| ≈ 1, E ≈ −2 per spin); above T_c it's disordered (|M| small, and decreasing as L grows). The specific heat peaks at T = 2.3 and the susceptibility at T = 2.4, close to Onsager's 2.269: on a finite lattice the peaks are rounded and shifted to slightly higher temperature, more so for χ. Repeating with L = 8, 16, 32 and extrapolating the peak positions (**finite-size scaling**) recovers T_c accurately. The error bar on |M| is largest at T = 2.3–2.4, the signature of critical slowing down. The acceptance rate rises from about 1% at T = 1.5, where almost every flip costs energy, to about 20% near T_c and 55% at T = 3.5.

The program does about 1.5 × 10⁸ spin-flip attempts, so it's compiled with optimisation (the `fast` flag: `-O2`, no run-time checks) to run in about a second.

**Extensions.** Implement the Wolff cluster algorithm, which flips whole clusters of aligned spins and nearly eliminates critical slowing down; measure the Binder cumulant U = 1 − ⟨M⁴⟩/(3⟨M²⟩²) for several L, whose curves cross at T_c; add an external field h and trace hysteresis loops below T_c.
:::
