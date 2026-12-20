---
title: Shared-Memory Parallelism with OpenMP
part: Part V · Performance and Parallel Computing
focus: ★★★ Core
time: 10 h
summary: Threads and shared memory; the OpenMP fork–join model and its directives (!$omp parallel, do, end do); data-sharing clauses (shared, private, firstprivate, default(none)) and why default(none) prevents bugs; race conditions and their cures (reduction, atomic, critical); loop scheduling (static, dynamic, guided) and load imbalance; collapse for nested loops; false sharing; tasks for irregular and recursive work; thread-safe random numbers; measuring speed-up, Amdahl's law and strong scaling; environment variables and thread affinity. Project: the Mandelbrot set computed in parallel, comparing schedules for an unbalanced workload, measuring speed-up and estimating the set's area.
---

Every modern CPU has many cores, and a serial program uses one of them. **OpenMP** is the standard way to use all of them from Fortran: you add directives (special comments) to existing code, and the compiler splits loops and regions across **threads** that share the program's memory. Done well, a well-chosen loop runs nearly N times faster on N cores; done carelessly, it produces wrong answers that change from run to run. This module teaches both the directives and the discipline. Blocks marked **omp** are compiled with `-fopenmp` and run with one thread per core of the machine behind the browser runner (typically 2); on your own computer, set the number of threads with the environment variable `OMP_NUM_THREADS`.

## 23.1 Threads and the fork–join model

A program starts with one thread (the **master**). At a `!$omp parallel` region it **forks** a team of threads that all execute the region, then **joins** them at the end:

```fortran omp
program hello_threads
    use omp_lib
    implicit none
    integer :: tid, nthreads
    print '(a, i0)', 'before the region, threads available: ', omp_get_max_threads()
    !$omp parallel private(tid, nthreads)
    tid = omp_get_thread_num()
    nthreads = omp_get_num_threads()
    !$omp critical
    print '(a, i0, a, i0)', 'hello from thread ', tid, ' of ', nthreads
    !$omp end critical
    !$omp end parallel
    print '(a)', 'after the region: one thread again'
end program hello_threads
```

The hello lines, one per thread, appear in an **unpredictable order**; run the example several times to see it change. Directives start with the sentinel `!$omp`, so compilers without OpenMP support treat them as comments and the program still runs serially. The `omp_lib` module provides run-time functions; lines starting with `!$ ` (conditional compilation) are compiled only when OpenMP is enabled.

## 23.2 Parallel loops and data sharing

The most common directive splits the iterations of a `do` loop among the threads:

```fortran omp
program parallel_loop
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n = 10000000
    real(dp), allocatable :: x(:), y(:)
    real(dp) :: a
    integer :: i
    allocate (x(n), y(n))
    a = 2.0_dp
    !$omp parallel do default(none) shared(x, y, a) private(i)
    do i = 1, n
        x(i) = real(i, dp) / n
        y(i) = a * x(i) + sin(x(i))
    end do
    !$omp end parallel do
    print '(a, f12.6)', 'y(n) = ', y(n)
end program parallel_loop
```

Every variable in a parallel region is either **shared** (one copy, seen by all threads) or **private** (one copy per thread, uninitialised on entry). The rules:

- `default(none)` forces you to declare the status of every variable. **Always use it**: it turns forgotten privatisation, the most common OpenMP bug, into a compile-time error.
- Loop indices of the parallel loop are private automatically, but listing them is harmless and clear.
- `firstprivate(v)`: private, initialised with the value from before the region. `lastprivate(v)`: the value from the last iteration is copied out.
- Each iteration must be **independent**: no iteration may read what another writes.

## 23.3 Race conditions and reductions

A **race condition** occurs when threads read and write the same shared variable without coordination. The classic example is a sum:

```fortran omp
program race
    implicit none
    integer, parameter :: n = 1000000
    integer :: i
    integer :: total_race, total_reduction
    total_race = 0
    total_reduction = 0
    !$omp parallel do default(none) shared(total_race)
    do i = 1, n
        total_race = total_race + 1           ! read, add, write: threads overwrite each other
    end do
    !$omp end parallel do
    !$omp parallel do default(none) reduction(+:total_reduction)
    do i = 1, n
        total_reduction = total_reduction + 1
    end do
    !$omp end parallel do
    print '(a, i0, a, i0)', 'with a race: ', total_race, '    with reduction: ', total_reduction
end program race
```

With the race the total is usually below 1 000 000 and different every run, but on a lightly loaded machine it may come out right several times in a row, which is exactly what makes races treacherous: a test that passes proves nothing. With `reduction(+:total_reduction)` each thread sums into its own private copy, and the copies are combined at the end: correct and fast. Reductions exist for `+`, `*`, `max`, `min`, `.and.`, `.or.`, `iand`, …, and work on arrays too.

For updates that don't fit a reduction:

- `!$omp atomic`: makes one simple update (`x = x + expr`, …) indivisible; cheap for occasional updates.
- `!$omp critical`: only one thread at a time executes the enclosed block; general but serialising, so keep it short and rare.

:::quiz multi
In `!$omp parallel do default(none) shared(a, b, n) private(i, tmp)`, which statements are true?
- [x] Each thread has its own `tmp`, uninitialised at the start of the region
- [x] All threads read and write the same arrays `a` and `b`
- [ ] `tmp` keeps its value from before the region
- [x] Forgetting to list a variable used in the loop is a compile-time error because of `default(none)`
- [ ] Iterations are executed in order, i = 1, 2, 3, …
> `private` variables start undefined (use `firstprivate` to copy in a value). Iterations are distributed among threads, so their order is unspecified.
:::

:::exercise Parallel numerical integration of π
π = ∫₀¹ 4/(1 + x²) dx. The function below approximates it with the midpoint rule using `n` intervals, in an OpenMP parallel loop, but the sum is a **race**. Fix it with a reduction (and declare data sharing with `default(none)`), so that the result is correct whatever the number of threads.

```fortran starter omp
module pi_omp
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    real(dp) function pi_midpoint(n) result(s)
        integer, intent(in) :: n
        real(dp) :: h, x
        integer :: i
        h = 1.0_dp / n
        s = 0.0_dp
        !$omp parallel do shared(s)
        do i = 1, n
            x = (i - 0.5_dp) * h
            s = s + 4.0_dp / (1.0_dp + x * x)
        end do
        !$omp end parallel do
        s = s * h
    end function pi_midpoint
end module pi_omp
```

```fortran solution omp
module pi_omp
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    real(dp) function pi_midpoint(n) result(s)
        integer, intent(in) :: n
        real(dp) :: h, x
        integer :: i
        h = 1.0_dp / n
        s = 0.0_dp
        !$omp parallel do default(none) shared(h, n) private(i, x) reduction(+:s)
        do i = 1, n
            x = (i - 0.5_dp) * h
            s = s + 4.0_dp / (1.0_dp + x * x)
        end do
        !$omp end parallel do
        s = s * h
    end function pi_midpoint
end module pi_omp
```

```fortran tests omp
program test_pi_omp
    use pi_omp
    use check_mod
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    call check_close('n = 10^6', pi_midpoint(1000000), pi, 1.0e-12_dp)
    call check_close('n = 10^7', pi_midpoint(10000000), pi, 1.0e-12_dp)
    call check_close('n = 1000 (midpoint error ~ h^2/24)', pi_midpoint(1000), pi, 1.0e-7_dp)
    call check_done()
end program test_pi_omp
```

**Line by line.** The starter has two races: every thread updates the shared `s`, so updates are lost, and `x` is shared by default (it's declared outside the loop), so one thread can overwrite another's `x` between computing and using it. `private(x)` gives each thread its own `x`; `reduction(+:s)` gives each its own partial sum, combined at the end. With `default(none)`, `h` and `n` must be listed as shared (read-only use is fine). The parallel result can differ from the serial one in the last bits, because the partial sums are added in a different order (Module 14), which is why the test uses a tolerance.
:::

## 23.4 Scheduling and load balance

`!$omp do schedule(kind, chunk)` controls how iterations are assigned:

| Schedule | Assignment | Use when |
|---|---|---|
| `static` (default in practice) | equal contiguous blocks, decided in advance | every iteration costs the same |
| `static, c` | round-robin chunks of c | mild imbalance, cache-friendly chunks |
| `dynamic, c` | threads grab chunks of c as they finish | iterations vary unpredictably |
| `guided, c` | dynamic with chunks shrinking from large to c | varying cost, lower overhead than dynamic |

If one thread gets the expensive iterations, the others wait at the end of the loop (**load imbalance**). The project measures this on the Mandelbrot set, where some rows cost hundreds of times more than others.

**Nested loops**: `collapse(2)` merges two perfectly nested loops into one iteration space, giving more parallelism when the outer loop is short.

## 23.5 Performance pitfalls

- **Too little work**: starting a parallel region costs microseconds; parallelising a loop of 100 cheap iterations makes it slower. Parallelise the outermost loop with enough work.
- **False sharing**: threads writing to *different* variables that share a **cache line** (64 bytes) force the line to bounce between cores. Per-thread counters in an array `count(0:nthreads-1)` are the classic case; use reductions or pad the data.
- **Memory bandwidth**: a memory-bound loop (Module 22) saturates the memory bus with a few threads; adding more cores doesn't help.
- **NUMA**: on multi-socket nodes, memory is attached to sockets. Pages are placed where they're first touched, so initialise arrays in parallel with the same distribution as they'll be used (**first touch**), and pin threads with `OMP_PROC_BIND=close` or `spread` and `OMP_PLACES=cores`.
- **Serial fractions**: **Amdahl's law**: if a fraction s of the run time can't be parallelised, the speed-up on p cores is at most 1/(s + (1 − s)/p): with s = 5%, never more than 20×.

:::quiz single
A program spends 90% of its run time in a loop that parallelises perfectly and 10% in serial code. What is the best possible speed-up on 8 cores, and the limit with unlimited cores?
- [ ] 8× and unlimited
- [ ] 7.2× and 90×
- [x] About 4.7× and 10×
- [ ] About 2× and 8×
> Amdahl's law: speed-up = 1/(s + (1 − s)/p) = 1/(0.1 + 0.9/8) ≈ 4.7 on 8 cores, and at most 1/s = 10 however many cores you add. The serial 10% dominates quickly.
:::

## 23.6 Tasks and thread safety

Loops aren't the only parallelism. **Tasks** create units of work dynamically, ideal for recursion and irregular structures (trees, adaptive refinement):

```fortran omp
module fib_tasks
    implicit none
contains
    recursive integer function fib(n) result(f)
        integer, intent(in) :: n
        integer :: a, b
        if (n < 20) then                         ! small problems: serial (a task has overhead)
            f = fib_serial(n)
            return
        end if
        !$omp task shared(a) firstprivate(n)
        a = fib(n - 1)
        !$omp end task
        !$omp task shared(b) firstprivate(n)
        b = fib(n - 2)
        !$omp end task
        !$omp taskwait
        f = a + b
    end function fib

    recursive integer function fib_serial(n) result(f)
        integer, intent(in) :: n
        if (n < 2) then
            f = n
        else
            f = fib_serial(n - 1) + fib_serial(n - 2)
        end if
    end function fib_serial
end module fib_tasks

program tasks_demo
    use fib_tasks
    implicit none
    integer :: r
    !$omp parallel
    !$omp single                                  ! one thread starts the recursion; all execute tasks
    r = fib(32)
    !$omp end single
    !$omp end parallel
    print '(a, i0)', 'fib(32) = ', r
end program tasks_demo
```

(Naive recursive Fibonacci is a terrible algorithm, chosen only because its call tree is a simple example of irregular parallelism.)

**Thread safety.** Procedures called from parallel regions must be thread-safe: no writes to module variables or `save`d locals without synchronisation, no shared I/O units without `critical`. Random numbers need care: each thread should have its **own generator state** (Module 18); gfortran's `random_number` keeps per-thread state, but for reproducible results seed each thread explicitly or use your own per-thread generator objects. `pure` procedures are thread-safe by construction, another reason to write them.

:::exercise A parallel histogram
Write `subroutine histogram(x, nbins, counts)` in a module `hist_omp` that counts values of `x` (all in [0, 1)) into `nbins` equal bins, in parallel. Use an **array reduction** (`reduction(+:counts)`), so each thread fills its own private histogram and the histograms are summed at the end: no atomics, no races, no false sharing.

```fortran starter omp
module hist_omp
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine histogram(x, nbins, counts)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: nbins
        integer, intent(out) :: counts(nbins)
        integer :: i, b
        counts = 0
        !$omp parallel do default(shared) private(i, b, counts)
        do i = 1, size(x)
            b = min(nbins, 1 + int(x(i) * nbins))
            counts(b) = counts(b) + 1
        end do
        !$omp end parallel do
    end subroutine histogram
end module hist_omp
```

```fortran solution omp
module hist_omp
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine histogram(x, nbins, counts)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: nbins
        integer, intent(out) :: counts(nbins)
        integer :: i, b
        counts = 0
        !$omp parallel do default(none) shared(x, nbins) private(i, b) reduction(+:counts)
        do i = 1, size(x)
            b = min(nbins, 1 + int(x(i) * nbins))
            counts(b) = counts(b) + 1
        end do
        !$omp end parallel do
    end subroutine histogram
end module hist_omp
```

```fortran tests omp
program test_hist_omp
    use hist_omp
    use check_mod
    implicit none
    real(dp), allocatable :: x(:)
    integer :: counts(10), i
    allocate (x(2000000))
    x = [(real(mod(i * 7, 10), dp) / 10.0_dp + 0.05_dp, i = 1, size(x))]    ! exactly 200 000 per bin
    call histogram(x, 10, counts)
    call check_eq('total count', sum(counts), size(x))
    call check_eq('every bin has 200000', counts, [(200000, i = 1, 10)])
    call random_number(x)
    call histogram(x, 10, counts)
    call check_eq('random data: nothing lost', sum(counts), size(x))
    call check('random data: roughly uniform', all(abs(counts - 200000) < 3000))
    call check_done()
end program test_hist_omp
```

**Line by line.** The starter makes `counts` **private**: each thread counts into its own uninitialised copy, which is simply discarded at the end of the loop, so the caller sees all zeros. The tempting "fix" of making `counts` shared gives a race instead: two threads incrementing the same bin at the same moment lose an update, so the totals come out short and vary between runs, but only sometimes, so a test may even pass. `reduction(+:counts)` on an array gives each thread a private, zero-initialised copy of the whole histogram; at the end of the loop OpenMP adds the copies into `counts`. For a small number of bins this is the fastest approach: no synchronisation inside the loop and no false sharing. For millions of bins the private copies would cost too much memory, and atomics (`!$omp atomic` before the increment) become preferable.
:::

## Challenge questions

**1.** A parallel loop gives correct results with 1 thread and wrong, varying results with 4. What are the usual suspects?

:::answer Answer
A race condition: (1) a variable that should be private is shared, typically a temporary declared outside the loop (use `default(none)` to find it); (2) a sum, maximum or counter updated by all threads (use a reduction or atomic); (3) a real dependency between iterations, such as a(i) depending on a(i−1), which makes the loop not parallelisable as written; (4) a called procedure that isn't thread-safe (it writes a module variable or a `save`d local, or does I/O). Varying results between runs are the signature of a race.
:::

**2.** A code parallelised with OpenMP speeds up 3.5× on 4 cores but only 5× on 16 cores. Give three possible reasons.

:::answer Answer
(1) Amdahl's law: a serial fraction of about 15% caps the speed-up near 1/0.15 ≈ 6.7 no matter how many cores. (2) Memory bandwidth saturation: a memory-bound loop is limited by the memory bus, which a few cores already saturate. (3) Load imbalance or scheduling overhead: with more threads, uneven iteration costs or tiny chunks leave threads idle. Others: NUMA effects on a two-socket node (data first touched by one thread lives on one socket), false sharing, and synchronisation (critical sections, atomics) that serialises execution.
:::

**3.** Why should each thread in a Monte Carlo simulation have its own random number generator, and how should they be seeded?

:::answer Answer
A shared generator is a shared variable: concurrent calls either race (corrupting the state and producing correlated or repeated numbers) or are serialised by a lock (destroying the speed-up). The sequence each thread receives also depends on timing, so results aren't reproducible. Each thread should own a generator object, seeded deterministically and independently, for example from a master seed and the thread number through a mixing function such as SplitMix64, or by jumping ahead in a long-period generator (xoshiro's `jump`) so that the streams can't overlap.
:::

## Module project: the Mandelbrot set in parallel

**Goal.** A point c of the complex plane belongs to the Mandelbrot set if the iteration z ← z² + c, starting from z = 0, stays bounded (|z| ≤ 2) forever; in practice, for a maximum number of iterations. Points inside the set cost the maximum number of iterations, points far outside escape after a few, so the work is extremely **unbalanced**. Write a program that:

1. computes the escape count on a 650 × 600 grid of the region [−2, 0.6] × [−1.2, 1.2] (square pixels of side 0.004; rows in parallel);
2. times the computation with `schedule(static)`, `schedule(static, 1)`, `schedule(dynamic, 4)` and `schedule(guided)`, and with 1 thread for the speed-up;
3. estimates the **area** of the set from the fraction of points that never escape (the best estimates are about 1.5066);
4. draws a small ASCII picture.

:::answer Full solution with line-by-line explanation
```fortran omp
module mandel
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: max_iter = 1000
contains
    pure integer function escape_count(c) result(k)
        complex(dp), intent(in) :: c
        complex(dp) :: z
        z = (0.0_dp, 0.0_dp)
        do k = 0, max_iter - 1
            if (real(z)**2 + aimag(z)**2 > 4.0_dp) return     ! |z| > 2: certainly escapes
            z = z * z + c
        end do
        k = max_iter                                           ! never escaped: assume inside
    end function escape_count
end module mandel

program mandelbrot_omp
    use mandel
    use omp_lib
    implicit none
    integer, parameter :: nx = 650, ny = 600
    real(dp), parameter :: x0 = -2.0_dp, x1 = 0.6_dp, y0 = -1.2_dp, y1 = 1.2_dp
    integer, allocatable :: counts(:, :)
    character(len=12) :: names(5)
    real(dp) :: t, t_serial, area
    integer :: s, i, j, inside, n_threads
    character(len=60) :: line

    allocate (counts(nx, ny))
    names = [character(len=12) :: 'serial', 'static', 'static,1', 'dynamic,4', 'guided']
    n_threads = omp_get_max_threads()
    print '(a, i0, a)', 'threads: ', n_threads, ',  grid 650 x 600, max_iter 1000'
    do s = 1, 5
        t = omp_get_wtime()
        select case (s)
        case (1)
            call omp_set_num_threads(1)
            call compute_static()
            call omp_set_num_threads(n_threads)
        case (2)
            call compute_static()
        case (3)
            !$omp parallel do default(none) shared(counts) private(i, j) schedule(static, 1)
            do j = 1, ny
                do i = 1, nx
                    counts(i, j) = escape_count(point(i, j))
                end do
            end do
            !$omp end parallel do
        case (4)
            !$omp parallel do default(none) shared(counts) private(i, j) schedule(dynamic, 4)
            do j = 1, ny
                do i = 1, nx
                    counts(i, j) = escape_count(point(i, j))
                end do
            end do
            !$omp end parallel do
        case (5)
            !$omp parallel do default(none) shared(counts) private(i, j) schedule(guided)
            do j = 1, ny
                do i = 1, nx
                    counts(i, j) = escape_count(point(i, j))
                end do
            end do
            !$omp end parallel do
        end select
        t = omp_get_wtime() - t
        if (s == 1) t_serial = t
        print '(a12, f9.4, a, f6.2, a)', names(s), t, ' s   speed-up ', t_serial / t, 'x'
    end do

    inside = count(counts == max_iter)
    area = (x1 - x0) * (y1 - y0) * real(inside, dp) / (nx * ny)
    print '(/, a, f8.4, a)', 'estimated area of the set: ', area, '   (best estimates: 1.5066)'

    print '(/, a)', 'every 13th column and 30th row:'
    do j = 15, ny, 30
        line = ''
        do i = 7, nx, 13
            line(1 + i / 13:1 + i / 13) = shade(counts(i, j))
        end do
        print '(a)', line
    end do
contains
    pure character function shade(k)             ! darker for slower escape
        integer, intent(in) :: k
        if (k >= max_iter) then
            shade = '@'
        else if (k > 50) then
            shade = '%'
        else if (k > 15) then
            shade = '*'
        else if (k > 7) then
            shade = '+'
        else if (k > 3) then
            shade = '.'
        else
            shade = ' '
        end if
    end function shade

    pure complex(dp) function point(i, j)
        integer, intent(in) :: i, j
        point = cmplx(x0 + (i - 0.5_dp) * (x1 - x0) / nx, y0 + (j - 0.5_dp) * (y1 - y0) / ny, dp)
    end function point

    subroutine compute_static()
        !$omp parallel do default(none) shared(counts) private(i, j) schedule(static)
        do j = 1, ny
            do i = 1, nx
                counts(i, j) = escape_count(point(i, j))
            end do
        end do
        !$omp end parallel do
    end subroutine compute_static
end program mandelbrot_omp
```

**The workload.** Each grid point runs the iteration until |z|² exceeds 4 or 1000 iterations pass. Points in the set always take 1000 iterations; most points outside take fewer than 10. The set lies in the middle rows, so with `schedule(static)` the threads that get the middle block of rows do most of the work while the others sit idle.

**Schedules.** With 4 threads, `static` gives each thread 150 consecutive rows: the two middle blocks contain most of the set, so those two threads do most of the work and the speed-up stays near 2. `static, 1` deals out rows round-robin, so every thread gets a similar mix of cheap and expensive rows: nearly perfect balance for this symmetric picture. `dynamic, 4` hands out 4 rows at a time to whichever thread is free: robust for any workload, at a small cost per chunk. `guided` starts with large chunks and shrinks them, usually close to `dynamic`. With 4 threads on 4 free cores, expect speed-ups near 4 for the balanced schedules and near 2 for plain `static`. With 2 threads (as in the browser runner), `static` splits the rows into two halves, each containing half of the symmetric set, so it is already balanced and all schedules give about 2×: the imbalance appears from 3 threads on. Run it on your own multi-core machine with `OMP_NUM_THREADS=4` or 8 to see the difference. (`omp_get_wtime` measures wall-clock time; `cpu_time` would add up all threads' time.)

**Data sharing.** `counts` is shared, but each iteration writes a different element, so there's no race. `i` and `j` are private. `point` and `escape_count` are pure functions, thread-safe by construction. The internal subroutine `compute_static` accesses `counts`, `i` and `j` by host association, and the `default(none)` clause still requires their status to be stated.

**Area.** The fraction of grid points that never escape, times the area of the rectangle, estimates the area of the set. With 1000 iterations some points just outside the set are wrongly counted as inside, and the grid resolution adds a boundary error, so the estimate is a little above the best value of about 1.5066; increasing `max_iter` and the resolution brings it closer (slowly: the boundary is a fractal).

**Extensions.** Use `collapse(2)` and compare; compute the area with Monte Carlo points and per-thread random generators (Module 18) and give an error bar; write the counts as a PGM image file (Module 13) and view it; zoom into the "seahorse valley" near c = −0.75 + 0.1i with more iterations.
:::
