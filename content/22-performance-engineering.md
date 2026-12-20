---
title: Performance Engineering
part: Part V · Performance and Parallel Computing
focus: ★★★ Core
time: 10 h
summary: Measuring before optimising (system_clock, cpu_time, profilers such as gprof and perf); the memory hierarchy, cache lines and why memory, not arithmetic, usually limits speed; the roofline model and arithmetic intensity; loop order, blocking and tiling; vectorisation (SIMD) and what prevents it; compiler optimisation flags and reports (-O2, -O3, -march=native, -fopt-info-vec) and the dangers of -ffast-math; array temporaries, allocation in loops, expensive operations and precomputation; data layout (array of structures versus structure of arrays). Project: speeding up a Lennard-Jones force calculation from an all-pairs O(N²) loop to an O(N) cell-list algorithm, with timings and a correctness check at every step.
---

Fortran's reputation rests on speed, but speed isn't automatic: the same algorithm can run 100 times faster or slower depending on how it uses memory, how well the compiler can vectorise it, and whether a better algorithm exists. Performance engineering is an empirical discipline: **measure**, find the bottleneck, understand why it's slow, change one thing, measure again. This module gives you the mental model and the techniques. Examples here use the `fast` flag (compiled with `-O2`, no run-time checks), because timing unoptimised code is meaningless.

## 22.1 Measure first

Programmers are notoriously bad at guessing where time goes. Measure:

- **Wall-clock time** with `system_clock` (use an `int64` count for resolution), the time a user waits; **CPU time** with `cpu_time`, which for parallel programs sums over threads.
- A **profiler** shows where the time is spent: `gprof` (compile with `-pg`), `perf record`/`perf report` on Linux (no recompilation, just `-g`), Intel VTune, or AMD uProf. Look at the few routines that dominate; optimising anything else is wasted effort (**Amdahl's law**: if a routine takes 10% of the time, making it infinitely fast saves only 10%).

```fortran fast
module timer
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    implicit none
    integer(int64), private :: t_start, rate
contains
    subroutine tic()
        call system_clock(t_start, rate)
    end subroutine tic
    real(dp) function toc()
        integer(int64) :: t
        call system_clock(t)
        toc = real(t - t_start, dp) / real(rate, dp)
    end function toc
end module timer

program measure
    use timer
    implicit none
    integer, parameter :: n = 2000
    real(dp), allocatable :: a(:, :)
    real(dp) :: s, t_row, t_col
    integer :: i, j
    allocate (a(n, n))
    call random_number(a)
    call tic()
    s = 0.0_dp
    do i = 1, n                     ! outer loop over rows: inner loop jumps n elements (stride n)
        do j = 1, n
            s = s + a(i, j)
        end do
    end do
    t_row = toc()
    print '(a, es12.4, f8.4, a)', 'row order    sum = ', s, t_row, ' s'
    call tic()
    s = 0.0_dp
    do j = 1, n                     ! inner loop down a column: stride 1
        do i = 1, n
            s = s + a(i, j)
        end do
    end do
    t_col = toc()
    print '(a, es12.4, f8.4, a)', 'column order sum = ', s, t_col, ' s'
    print '(a, f6.1, a)', 'speed-up from loop order: ', t_row / t_col, 'x'
end program measure
```

The two loops do identical arithmetic on 32 MB of data, yet the column-order loop is several times faster. (The two sums may differ in the last digits: the additions happen in a different order.)

## 22.2 The memory hierarchy

A modern core can perform tens of floating-point operations per nanosecond, but fetching a value from main memory takes about 100 ns. Caches bridge the gap:

| Level | Typical size | Latency | Bandwidth per core |
|---|---|---|---|
| Registers | ~1 KB | 0 cycles | — |
| L1 cache | 32–64 KB | ~4 cycles | ~100–200 GB/s |
| L2 cache | 0.5–2 MB | ~12 cycles | ~50–100 GB/s |
| L3 cache (shared) | 10–100 MB | ~40 cycles | ~20–50 GB/s |
| Main memory | GBs | ~100 ns (300 cycles) | ~5–20 GB/s |

Memory moves in **cache lines** of 64 bytes (8 doubles). Reading one double loads its seven neighbours too; if the code uses them next (**spatial locality**), they're free. Reusing data while it's still in cache (**temporal locality**) avoids reloading it. Hardware **prefetchers** recognise sequential access patterns and fetch ahead. Hence the rules:

1. Access arrays with **stride 1**: in Fortran, the **first index varies fastest** in the innermost loop.
2. **Reuse** data while it's in cache: block loops so that working sets fit (section 22.4).
3. Prefer **contiguous** data structures (arrays, structure of arrays) over pointer-linked ones.

:::widget cachesim
:::

## 22.3 The roofline model

How fast *can* a loop run? Each kernel has an **arithmetic intensity** I = (floating-point operations) / (bytes moved from memory). A machine with peak compute P (flop/s) and memory bandwidth B (bytes/s) can reach at most

performance ≤ min(P, I × B).

- **Memory-bound** kernels (I small) are limited by bandwidth: vector updates like `y = a*x + y` (2 flops per 24 bytes, I ≈ 0.08), stencils, sparse matrix-vector products. Most scientific code is here. Optimising the arithmetic does nothing; reduce data movement instead (fewer passes over the data, smaller types, better reuse).
- **Compute-bound** kernels (I large) can approach peak: dense matrix multiplication (I grows with the block size), N-body force calculations, special functions. For these, vectorisation and instruction-level parallelism matter.

The ridge point I = P/B is typically 5–20 flops/byte on current CPUs: below it, a kernel is memory-bound.

:::quiz single
A loop computes `y(i) = y(i) + a * x(i)` for 10⁸ double-precision elements on a machine with 20 GB/s memory bandwidth and 100 Gflop/s peak. Roughly how long will it take at best?
- [ ] 2 ms: 2 × 10⁸ flops at 100 Gflop/s
- [x] About 0.12 s: 2.4 GB of traffic at 20 GB/s
- [ ] 0.012 s: the data fit in cache
- [ ] It depends only on the clock frequency
> Each element moves 24 bytes (read x and y, write y), so 2.4 × 10⁹ bytes at 2 × 10¹⁰ bytes/s takes 0.12 s, while the arithmetic needs only 2 ms. The loop is memory-bound by a factor of 60; 800 MB of arrays don't fit in any cache.
:::

## 22.4 Blocking and tiling

When an algorithm touches data with two different strides, no single loop order is cache-friendly. Transposing a matrix reads `a` by columns and writes `b` by rows (or vice versa). **Blocking** (tiling) processes the matrix in small tiles that fit in cache, so both the reads and the writes within a tile hit cached lines:

```fortran fast
program blocked_transpose
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    implicit none
    integer, parameter :: n = 4096, bs = 32
    real(dp), allocatable :: a(:, :), b(:, :)
    integer :: i, j, ii, jj
    integer(int64) :: t0, t1, rate
    allocate (a(n, n), b(n, n))
    call random_number(a)

    call system_clock(t0, rate)
    do j = 1, n                                     ! naive: reads a down columns, writes b across rows
        do i = 1, n
            b(j, i) = a(i, j)
        end do
    end do
    call system_clock(t1)
    print '(a, f8.4, a)', 'naive transpose  : ', real(t1 - t0, dp) / rate, ' s'

    call system_clock(t0)
    do jj = 1, n, bs                                ! blocked: one bs x bs tile at a time
        do ii = 1, n, bs
            do j = jj, min(jj + bs - 1, n)
                do i = ii, min(ii + bs - 1, n)
                    b(j, i) = a(i, j)
                end do
            end do
        end do
    end do
    call system_clock(t1)
    print '(a, f8.4, a)', 'blocked transpose: ', real(t1 - t0, dp) / rate, ' s'
    print '(a, l1)', 'correct: ', all(abs(b - transpose(a)) <= 0.0_dp)
end program blocked_transpose
```

The 32 × 32 tile of `b` (8 KB) stays in L1 cache while it's written, so each of its cache lines is loaded once instead of up to 8 times. The same idea, applied at several cache levels and combined with register blocking, is how optimised BLAS reaches 80–90% of peak on matrix multiplication.

:::exercise A cache-blocked transpose
Write `subroutine transpose_blocked(a, b, bs)` in a module `tiling` that sets b = aᵀ for a rectangular `a(m, n)` and `b(n, m)` by processing `bs × bs` tiles, handling dimensions that aren't multiples of `bs` (the last tiles are smaller). The tests check the result against the intrinsic `transpose` for several shapes and block sizes.

```fortran starter
module tiling
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine transpose_blocked(a, b, bs)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(in) :: bs
        integer :: i, j
        do j = 1, size(a, 2), bs
            do i = 1, size(a, 1), bs
                b(j, i) = a(i, j)
            end do
        end do
    end subroutine transpose_blocked
end module tiling
```

```fortran solution
module tiling
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine transpose_blocked(a, b, bs)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: b(:, :)
        integer, intent(in) :: bs
        integer :: i, j, ii, jj, m, n
        m = size(a, 1)
        n = size(a, 2)
        do jj = 1, n, bs
            do ii = 1, m, bs
                do j = jj, min(jj + bs - 1, n)           ! min() clips the last, partial tiles
                    do i = ii, min(ii + bs - 1, m)
                        b(j, i) = a(i, j)
                    end do
                end do
            end do
        end do
    end subroutine transpose_blocked
end module tiling
```

```fortran tests
program test_tiling
    use tiling
    use check_mod
    implicit none
    real(dp), allocatable :: a(:, :), b(:, :)
    integer :: shapes(2, 4), k
    shapes = reshape([64, 64, 100, 37, 5, 200, 1, 1], [2, 4])
    do k = 1, 4
        allocate (a(shapes(1, k), shapes(2, k)), b(shapes(2, k), shapes(1, k)))
        call random_number(a)
        call transpose_blocked(a, b, 16)
        call check_close('bs = 16, shape #' // achar(iachar('0') + k), b, transpose(a), 0.0_dp)
        call transpose_blocked(a, b, 7)
        call check_close('bs = 7, shape #' // achar(iachar('0') + k), b, transpose(a), 0.0_dp)
        deallocate (a, b)
    end do
    call check_done()
end program test_tiling
```

**Line by line.** The two outer loops step through tile corners (`jj`, `ii`) with stride `bs`; the two inner loops cover one tile, with `min(…)` clipping tiles at the right and bottom edges, so any shape works, including 1 × 1 and shapes smaller than a tile. The innermost loop runs over `i`, the first index of `a`, so reads are stride-1 within each tile column; the writes to `b(j, i)` have stride n, but they stay within a tile that fits in cache. The test compares with exact equality: a transpose copies values, so there is no rounding.
:::

## 22.5 Vectorisation

Modern CPUs have **SIMD** (single instruction, multiple data) units: one AVX2 instruction processes 4 doubles, AVX-512 processes 8. Compilers **auto-vectorise** simple loops, which can give a 2–8× speed-up for compute-bound code. They succeed when:

- the trip count is known on entry and iterations are **independent**;
- access is **contiguous** (stride 1), ideally to `contiguous` arrays;
- there's no **aliasing** doubt (Fortran's rules help: dummy arguments may be assumed not to overlap, a big advantage over C);
- the body has no calls to non-inlined procedures, no I/O, and simple or no branches (`merge` and masked operations vectorise; `if` often can, via masking).

Things that prevent vectorisation: loop-carried dependencies (`a(i) = a(i-1) + …`), indirect addressing (`x(idx(i))`, which needs gathers), function calls, early exits. Ask the compiler what it did:

```text
gfortran -O3 -march=native -fopt-info-vec-optimized   kernel.f90    # loops it vectorised
gfortran -O3 -march=native -fopt-info-vec-missed      kernel.f90    # and why it didn't
```

**Compiler flags.** `-O2` is a safe default; `-O3` adds more aggressive loop transformations; `-march=native` uses every instruction set of the machine you compile on (so the binary may not run on older CPUs). **`-ffast-math`** lets the compiler reorder floating-point operations as if they were associative, use reciprocal approximations, and assume no NaNs or infinities exist. It often speeds up reductions considerably, but it breaks compensated summation (Module 14), NaN checks and the reproducibility of results. Use it only where you have verified that it's harmless, never globally by default.

:::quiz multi
Which loops can a compiler readily vectorise?
- [x] `do i = 1, n; c(i) = a(i) * b(i) + d; end do`
- [ ] `do i = 2, n; a(i) = a(i - 1) * 0.5 + b(i); end do`
- [x] `do i = 1, n; y(i) = merge(x(i), 0.0, x(i) > 0.0); end do`
- [ ] `do i = 1, n; if (x(i) < 0) exit; s = s + x(i); end do`
- [x] `s = sum(x(1:n)**2)`, a reduction
> The second has a loop-carried dependency (each iteration needs the previous result); the fourth has an early exit. Reductions vectorise with several partial sums.
:::

## 22.6 Hidden costs

- **Array temporaries**: expressions with overlapping sections (`a(2:n) = a(1:n-1) + …`), non-contiguous actual arguments passed to explicit-shape or `contiguous` dummies, and some intrinsics allocate hidden copies. `-Warray-temporaries` lists them (Module 6).
- **Allocation inside loops**: allocating and freeing a work array every iteration (including automatic arrays in a frequently called routine, and allocatable function results) costs time; hoist the allocation out, or pass a work array in.
- **Expensive operations** in inner loops: a division costs 10–20 times an addition; `exp`, `log`, `sin` and `**` with a real exponent cost 20–100. Multiply by a precomputed reciprocal; write `x**2` and `x**3` with integer exponents (compiled into multiplications); precompute tables when arguments repeat; avoid `sqrt` when comparing distances (compare squares).
- **I/O**: formatted output of large arrays is slow; write binary (Module 13), and never print inside a hot loop.
- **Data layout**: an array of structures wastes bandwidth when a loop uses only some components; a structure of arrays streams exactly the data needed (Module 9).

:::exercise Halve the work with Newton's third law
The force on each of N particles from a pairwise central force can be computed by looping over all ordered pairs (i, j), j ≠ i, which evaluates every interaction twice. Write `subroutine forces_half(x, f)` in a module `pairforce` that computes the same forces for the pair force **F**ᵢⱼ = (**r**ᵢ − **r**ⱼ)/|**r**ᵢ − **r**ⱼ|³ (a repulsive inverse-square force, positions `x(3, n)`, forces `f(3, n)`) visiting each **unordered** pair once (j > i) and adding the force to particle i and its negative to particle j. Avoid `sqrt` and division in favour of one `sqrt` and multiplications by the reciprocal where possible.

```fortran starter
module pairforce
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine forces_half(x, f)
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f(:, :)
        f = 0.0_dp * x
    end subroutine forces_half

    subroutine forces_full(x, f)                  ! reference: every ordered pair, used by the tests
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f(:, :)
        real(dp) :: d(3)
        integer :: i, j
        f = 0.0_dp
        do i = 1, size(x, 2)
            do j = 1, size(x, 2)
                if (j == i) cycle
                d = x(:, i) - x(:, j)
                f(:, i) = f(:, i) + d / norm2(d)**3
            end do
        end do
    end subroutine forces_full
end module pairforce
```

```fortran solution
module pairforce
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine forces_half(x, f)
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f(:, :)
        real(dp) :: d(3), r2, inv_r, fij(3)
        integer :: i, j, n
        n = size(x, 2)
        f = 0.0_dp
        do i = 1, n - 1
            do j = i + 1, n                       ! each unordered pair once
                d = x(:, i) - x(:, j)
                r2 = d(1)**2 + d(2)**2 + d(3)**2
                inv_r = 1.0_dp / sqrt(r2)         ! one sqrt and one division per pair
                fij = d * (inv_r * inv_r * inv_r)
                f(:, i) = f(:, i) + fij
                f(:, j) = f(:, j) - fij           ! Newton's third law
            end do
        end do
    end subroutine forces_half

    subroutine forces_full(x, f)                  ! reference: every ordered pair, used by the tests
        real(dp), intent(in) :: x(:, :)
        real(dp), intent(out) :: f(:, :)
        real(dp) :: d(3)
        integer :: i, j
        f = 0.0_dp
        do i = 1, size(x, 2)
            do j = 1, size(x, 2)
                if (j == i) cycle
                d = x(:, i) - x(:, j)
                f(:, i) = f(:, i) + d / norm2(d)**3
            end do
        end do
    end subroutine forces_full
end module pairforce
```

```fortran tests
program test_pairforce
    use pairforce
    use check_mod
    implicit none
    real(dp) :: x(3, 50), f_half(3, 50), f_full(3, 50), x2(3, 2), f2(3, 2)
    call random_number(x)
    x = 10.0_dp * x
    call forces_half(x, f_half)
    call forces_full(x, f_full)
    call check_close('same forces as the all-pairs loop', f_half, f_full, 1.0e-10_dp)
    call check_close('total force is zero (momentum conservation)', sum(f_half, dim=2), &
                     [0.0_dp, 0.0_dp, 0.0_dp], 1.0e-10_dp)
    x2 = reshape([0.0_dp, 0.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, 0.0_dp], [3, 2])
    call forces_half(x2, f2)
    call check_close('two particles 2 apart: force 1/4', f2(:, 2), [0.25_dp, 0.0_dp, 0.0_dp], 1.0e-15_dp)
    call check_done()
end program test_pairforce
```

**Line by line.** Visiting each unordered pair once halves the number of distance and force evaluations, the most expensive part, at the cost of writing to two particles per pair. The reciprocal distance is computed once with one `sqrt` and one division; r⁻³ is then two multiplications, compared with `norm2(d)**3` (a square root plus a real power) in the reference. The tests compare with the all-pairs version, check that the forces sum to zero (Newton's third law makes total momentum conserved exactly, up to rounding), and verify one case by hand.
:::

## Challenge questions

**1.** After vectorising and tuning, a stencil code runs at 5% of the CPU's peak flop rate. Is it badly optimised?

:::answer Answer
Not necessarily. A typical stencil does a handful of flops per grid point while moving tens of bytes, an arithmetic intensity well below 1 flop/byte, so the roofline bound is memory bandwidth × intensity, often just a few per cent of peak. The right question is how close it comes to the *memory-bandwidth* bound (measure bytes moved per second and compare with a STREAM benchmark). To go faster, reduce data movement: fuse loops so that each array is read once per step, use temporal blocking (several time steps per cache tile), or use smaller data types where accuracy allows.
:::

**2.** A routine called 10⁶ times declares an automatic array `real(dp) :: work(n)` with n = 10⁵. Profiling shows much of the time in memory allocation and page faults. What can you do?

:::answer Answer
Each call allocates 800 KB on the stack (or the heap, with some compiler flags), and touching fresh memory pages costs page faults; doing it 10⁶ times dominates. Allocate the work array once, outside the hot path: pass it in from the caller, keep it in a derived-type object that persists between calls, or use a module-level allocatable that is allocated once and reused (with care for thread safety). Large automatic arrays also risk stack overflow (Module 6).
:::

**3.** Why can Fortran compilers often vectorise loops that a C compiler would not, given identical source logic?

:::answer Answer
Aliasing. In C, two pointer arguments `double *a, double *b` may point to overlapping memory, so writing `a[i]` might change `b[i+1]`; unless it can prove otherwise (or the programmer adds `restrict`), the compiler must preserve the sequential order and often can't vectorise. Fortran's rules forbid modifying a dummy argument through another argument that overlaps it (unless they're pointers or targets), so the compiler may assume array arguments don't alias, reorder memory operations freely, and vectorise. This is one of the historical reasons Fortran numerical code is fast.
:::

## Module project: from O(N²) to O(N) forces

**Goal.** In molecular dynamics, the Lennard-Jones force is cut off at r_c = 2.5σ, so each particle interacts with only a few dozen neighbours, yet a naive code checks all N(N − 1)/2 pairs. Starting from that naive version, apply three optimisations, measuring the time and checking that the forces stay the same each time:

1. **all pairs**, comparing distances with `sqrt` and computing r⁻¹² with real powers;
2. **all pairs, optimised arithmetic**: compare squared distances with r_c², compute r⁻⁶ by multiplication;
3. **cell lists**: divide the box into cells of side ≥ r_c, bin the particles, and only check pairs in the same or neighbouring cells, which makes the work O(N);
4. compare the timings for N = 2 000, 8 000 and 32 000 particles at liquid density, with periodic boundaries.

:::answer Full solution with line-by-line explanation
```fortran fast
module lj_forces
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: rc = 2.5_dp
contains
    !> Version 1: all pairs, straightforward arithmetic.
    subroutine forces_naive(x, box, f, epot)
        real(dp), intent(in) :: x(:, :), box
        real(dp), intent(out) :: f(:, :), epot
        real(dp) :: d(3), r, fr
        integer :: i, j, n
        n = size(x, 2)
        f = 0.0_dp
        epot = 0.0_dp
        do i = 1, n - 1
            do j = i + 1, n
                d = x(:, i) - x(:, j)
                d = d - box * anint(d / box)                       ! minimum image convention
                r = sqrt(sum(d**2))
                if (r < rc) then
                    epot = epot + 4.0_dp * (r**(-12.0_dp) - r**(-6.0_dp))
                    fr = 24.0_dp * (2.0_dp * r**(-13.0_dp) - r**(-7.0_dp))   ! -dV/dr
                    f(:, i) = f(:, i) + fr * d / r
                    f(:, j) = f(:, j) - fr * d / r
                end if
            end do
        end do
    end subroutine forces_naive

    !> The force between a pair given its separation d and squared distance r2 < rc^2.
    pure subroutine pair(d, r2, fij, e)
        real(dp), intent(in) :: d(3), r2
        real(dp), intent(out) :: fij(3), e
        real(dp) :: ir2, ir6
        ir2 = 1.0_dp / r2
        ir6 = ir2 * ir2 * ir2
        e = 4.0_dp * ir6 * (ir6 - 1.0_dp)
        fij = (24.0_dp * ir2 * ir6 * (2.0_dp * ir6 - 1.0_dp)) * d   ! (-dV/dr)/r times d
    end subroutine pair

    !> Version 2: all pairs, squared distances, no sqrt and no real powers.
    subroutine forces_squared(x, box, f, epot)
        real(dp), intent(in) :: x(:, :), box
        real(dp), intent(out) :: f(:, :), epot
        real(dp) :: d(3), r2, fij(3), e, inv_box
        integer :: i, j, n
        n = size(x, 2)
        inv_box = 1.0_dp / box
        f = 0.0_dp
        epot = 0.0_dp
        do i = 1, n - 1
            do j = i + 1, n
                d = x(:, i) - x(:, j)
                d = d - box * anint(d * inv_box)
                r2 = d(1)**2 + d(2)**2 + d(3)**2
                if (r2 < rc * rc) then
                    call pair(d, r2, fij, e)
                    epot = epot + e
                    f(:, i) = f(:, i) + fij
                    f(:, j) = f(:, j) - fij
                end if
            end do
        end do
    end subroutine forces_squared

    !> Version 3: cell lists. Cells of side >= rc; each particle interacts only with its own cell
    !> and the 26 neighbouring cells (13 of them, to count each pair once).
    subroutine forces_cells(x, box, f, epot)
        real(dp), intent(in) :: x(:, :), box
        real(dp), intent(out) :: f(:, :), epot
        integer, allocatable :: head(:, :, :), next(:)
        integer :: nc, n, i, j, c(3), cn(3), k, ix, iy, iz
        integer, parameter :: half(3, 13) = reshape([ &        ! 13 of the 26 neighbour offsets
            1, 0, 0,  1, 1, 0,  0, 1, 0,  -1, 1, 0, &
            1, 0, 1,  1, 1, 1,  0, 1, 1,  -1, 1, 1,  -1, 0, 1,  -1, -1, 1,  0, -1, 1,  1, -1, 1,  0, 0, 1], [3, 13])
        real(dp) :: d(3), r2, fij(3), e, cell_size, inv_box
        n = size(x, 2)
        nc = max(3, int(box / rc))                            ! at least 3 cells per side
        cell_size = box / nc
        inv_box = 1.0_dp / box
        allocate (head(0:nc - 1, 0:nc - 1, 0:nc - 1), next(n))
        head = 0
        do i = 1, n                                           ! build linked lists of particles per cell
            c = modulo(int(floor(x(:, i) / cell_size)), nc)
            next(i) = head(c(1), c(2), c(3))
            head(c(1), c(2), c(3)) = i
        end do
        f = 0.0_dp
        epot = 0.0_dp
        do iz = 0, nc - 1
            do iy = 0, nc - 1
                do ix = 0, nc - 1
                    i = head(ix, iy, iz)
                    do while (i > 0)                          ! pairs within the same cell
                        j = next(i)
                        do while (j > 0)
                            call add_pair(i, j)
                            j = next(j)
                        end do
                        i = next(i)
                    end do
                    do k = 1, 13                              ! pairs with 13 neighbouring cells
                        cn = modulo([ix, iy, iz] + half(:, k), nc)
                        i = head(ix, iy, iz)
                        do while (i > 0)
                            j = head(cn(1), cn(2), cn(3))
                            do while (j > 0)
                                call add_pair(i, j)
                                j = next(j)
                            end do
                            i = next(i)
                        end do
                    end do
                end do
            end do
        end do
    contains
        subroutine add_pair(p, q)
            integer, intent(in) :: p, q
            d = x(:, p) - x(:, q)
            d = d - box * anint(d * inv_box)
            r2 = d(1)**2 + d(2)**2 + d(3)**2
            if (r2 < rc * rc) then
                call pair(d, r2, fij, e)
                epot = epot + e
                f(:, p) = f(:, p) + fij
                f(:, q) = f(:, q) - fij
            end if
        end subroutine add_pair
    end subroutine forces_cells
end module lj_forces

program force_optimisation
    use lj_forces
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    integer, parameter :: sizes(3) = [1000, 4000, 16000]
    real(dp), parameter :: density = 0.8_dp
    real(dp), allocatable :: x(:, :), f1(:, :), f2(:, :), f3(:, :)
    real(dp) :: box, e1, e2, e3, t(3)
    integer :: k, n, m, i, j, l, p
    integer(int64) :: t0, t1, rate

    print '(a)', '      N    naive (s)   squared (s)   cells (s)    max |F2-F1|  max |F3-F2|'
    do k = 1, size(sizes)
        n = sizes(k)
        box = (n / density)**(1.0_dp / 3.0_dp)
        m = ceiling(real(n, dp)**(1.0_dp / 3.0_dp))           ! start on a cubic lattice (no overlaps)
        allocate (x(3, n), f1(3, n), f2(3, n), f3(3, n))
        p = 0
        do l = 0, m - 1
            do j = 0, m - 1
                do i = 0, m - 1
                    p = p + 1
                    if (p > n) exit
                    x(:, p) = ([i, j, l] + 0.5_dp) * box / m
                end do
            end do
        end do
        call random_number(f1)                               ! displace randomly by up to 0.1
        x = x + 0.2_dp * (f1 - 0.5_dp)

        t = -1.0_dp
        call system_clock(t0, rate)
        call forces_cells(x, box, f3, e3)
        call system_clock(t1)
        t(3) = real(t1 - t0, dp) / rate
        if (n <= 4000) then                                  ! the O(N^2) versions are too slow beyond
            call system_clock(t0)
            call forces_naive(x, box, f1, e1)
            call system_clock(t1)
            t(1) = real(t1 - t0, dp) / rate
            call system_clock(t0)
            call forces_squared(x, box, f2, e2)
            call system_clock(t1)
            t(2) = real(t1 - t0, dp) / rate
        else
            f1 = f3                                          ! nothing to compare with
            f2 = f3
        end if
        print '(i7, 3f13.4, 2es14.2)', n, t, maxval(abs(f2 - f1)), maxval(abs(f3 - f2))
        deallocate (x, f1, f2, f3)
    end do
    print '(a)', '(-1: not run, too slow)'
end program force_optimisation
```

**The physics.** Particles start on a cubic lattice (so no two overlap, which would give huge forces) and are displaced randomly; the box is periodic, and each pair uses the **minimum image** of the separation, d − box·anint(d/box). The potential is cut off at r_c = 2.5σ, the standard choice for simulating argon.

**Version 2: cheaper arithmetic.** Comparing r² with r_c² avoids the square root for the majority of pairs outside the cutoff; r⁻⁶ = (r⁻²)³ needs one division and two multiplications instead of calls to the general power function, and the force factor (−dV/dr)/r is written in terms of r⁻² and r⁻⁶ so no square root is needed at all. The minimum image uses a multiplication by the precomputed 1/box. The forces agree with version 1 to rounding error. The gain is modest, typically 10–50% depending on the compiler and CPU: most pairs lie outside the cutoff, so the loop is dominated by computing distances and the unpredictable branch, not by the expensive arithmetic inside it. Measuring tells you this; guessing would have suggested a big win.

**Version 3: a better algorithm.** Divide the box into nc³ cells of side ≥ r_c. Every interaction partner of a particle lies in its own cell or one of the 26 neighbours, so only those pairs are checked. Each cell keeps a **linked list** stored in two integer arrays: `head(cell)` is the first particle in the cell, `next(i)` the next particle after i (0 ends the list), built in O(N) with no allocation per cell. To count each pair once, a cell is paired with itself (j after i in its list) and with 13 of its 26 neighbours (the other 13 pairings happen from the other side). At this density each particle checks about 27 × 0.8 × r_c³ ≈ 340 candidates instead of N, so the work grows linearly with N.

**Results.** The all-pairs versions examine N(N − 1)/2 pairs, so quadrupling N from 1 000 to 4 000 multiplies their time by about 16. The cell version's time grows only about 4× (linear in N); already at N = 4 000 it's about six times faster, and at N = 16 000, where the all-pairs code would need about 16 times its N = 4 000 time (a couple of seconds), it takes a few hundredths of a second. The gap keeps widening: at a million particles, all pairs would take hours per step, cells a few seconds. All versions give the same forces to within rounding error (about 10⁻¹³; the differences come from the different order of summation). The lesson is the usual one: tuning the arithmetic gave tens of per cent; the algorithm gave orders of magnitude.

**Extensions.** Sort the particles by cell (so that particles in the same cell are adjacent in memory) and measure the extra gain from better locality; build a Verlet neighbour list with a skin distance that is reused for several time steps (Module 26); parallelise the cell loop with OpenMP (Module 23), taking care that two threads never update the same particle's force at the same time.
:::
