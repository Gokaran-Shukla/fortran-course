---
title: Parallel Fortran with Coarrays
part: Part V · Performance and Parallel Computing
focus: ★★☆ Important
time: 8 h
summary: Fortran's built-in parallel model: images (independent copies of the program), this_image and num_images; coarrays declared with codimensions and accessed remotely with square brackets; synchronisation (sync all, sync images, critical, locks and events) and the segment rules that make communication safe; collective subroutines (co_sum, co_max, co_min, co_broadcast, co_reduce); allocatable coarrays; domain decomposition and halo exchange; compiling with OpenCoarrays or Intel ifx, and how coarrays relate to MPI. Project: a 1-D heat-equation solver decomposed across images with halo exchange through coarrays, verified against the serial solution.
---

OpenMP (Module 23) shares memory among threads on one computer. To use many computers (the nodes of a cluster), each with its own memory, processes must **communicate**. The most widely used library for that is MPI (Module 25), but Fortran also has parallelism built into the language itself: **coarrays**, standardised in Fortran 2008 and extended in Fortran 2018. A coarray program runs as several **images** (copies of the program), each with its own memory, and any image can read or write another image's coarray variables with a simple syntax: `x[3]` is `x` on image 3.

In the browser, blocks marked **caf** are compiled with `-fcoarray=single`, which runs the program as **one image**; every example here is written to be correct for any number of images. To run with several images on your own machine, install OpenCoarrays (`caf prog.f90 -o prog`, then `cafrun -n 4 ./prog`) or use Intel ifx (`ifx -coarray=shared -coarray-num-images=4 prog.f90`).

## 24.1 Images

```fortran caf
program images
    implicit none
    integer :: me, n
    me = this_image()                 ! 1, 2, ..., num_images()
    n = num_images()
    print '(a, i0, a, i0)', 'hello from image ', me, ' of ', n
    sync all                          ! wait until every image gets here
    if (me == 1) print '(a)', 'all images have said hello'
end program images
```

All images run the same program (SPMD: single program, multiple data); they differ only in what `this_image()` returns, which they use to divide the work. Images run independently, so output from different images is interleaved unpredictably. `sync all` is a **barrier**: no image continues until all have reached it.

## 24.2 Coarrays and remote access

A variable declared with a **codimension** in square brackets exists on every image:

```fortran caf
program coarray_basics
    implicit none
    integer :: counter[*]                    ! one integer on every image
    real :: block(4)[*]                      ! a 4-element array on every image
    integer :: me, n, left, right
    me = this_image()
    n = num_images()
    counter = 10 * me                        ! no brackets: my own copy
    block = real(me)
    sync all                                 ! everyone has written before anyone reads
    right = merge(1, me + 1, me == n)        ! ring neighbours (periodic)
    left = merge(n, me - 1, me == 1)
    print '(a, i0, a, i0, a, i0)', 'image ', me, ': my right neighbour holds ', counter[right], &
          ', block(1) of the left one is ', int(block(1)[left])
end program coarray_basics
```

- `counter[*]`: the `*` means "as many images as there are". Coarrays must be the same size on every image (allocatable coarrays are allocated collectively).
- `counter` without brackets is the local copy; `counter[right]` reads the copy on image `right`. An assignment `x[k] = value` **writes** to another image.
- Remote access is one-sided: image `right` doesn't participate in the read. That's why synchronisation matters: image `me` must not read `counter[right]` before image `right` has written it, hence the `sync all`.

With one image, both neighbours are image 1 itself, so it reads its own values: the program is still correct.

## 24.3 Synchronisation and segments

The execution of each image is divided into **segments** by image control statements (`sync all`, `sync images`, `critical`, `lock`, `event post/wait`, allocation of coarrays). The rule: if one image writes a coarray variable and another reads or writes it, those accesses must be in **ordered** segments, separated by synchronisation. Otherwise the program has a race (and is non-conforming).

| Statement | Synchronises |
|---|---|
| `sync all` | all images (a barrier) |
| `sync images([2, 3])` | this image with images 2 and 3 only; cheaper than a global barrier |
| `critical … end critical` | one image at a time executes the block |
| `lock(l)` / `unlock(l)` | a lock variable of type `lock_type`, for mutual exclusion |
| `event post(e[k])` / `event wait(e)` | point-to-point signalling: producer and consumer |

Synchronising with only the images you communicate with (`sync images` with neighbours) scales far better than global barriers on thousands of images.

:::quiz multi
Which statements about coarrays are correct?
- [x] `x[3] = 1.0` on image 1 writes to the copy of `x` that lives on image 3
- [x] Reading `y[2]` right after image 2 assigns `y`, without synchronisation in between, is a race
- [ ] Every image must execute exactly the same statements in the same order
- [x] A coarray has the same shape on every image
- [ ] `sync all` copies every coarray to every image
> Images may follow different branches (they usually do, depending on `this_image()`). `sync all` only waits; it moves no data.
:::

## 24.4 Collective subroutines

Global operations such as sums and maxima over all images are provided as **collectives** (Fortran 2018), which the runtime implements efficiently (with tree algorithms, not one image at a time):

```fortran caf
program collectives
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n_total = 1000000
    integer :: me, n, lo, hi, i
    real(dp) :: partial, biggest, parameter_value
    me = this_image()
    n = num_images()
    lo = (me - 1) * n_total / n + 1              ! my share of 1..n_total
    hi = me * n_total / n
    partial = 0.0_dp
    do i = lo, hi
        partial = partial + 1.0_dp / real(i, dp)**2
    end do
    biggest = partial
    call co_sum(partial)                          ! every image now holds the total
    call co_max(biggest)
    parameter_value = 0.0_dp
    if (me == 1) parameter_value = 42.0_dp        ! e.g. read from an input file by image 1
    call co_broadcast(parameter_value, source_image=1)
    if (me == 1) then
        print '(a, f16.12, a, f16.12)', 'sum 1/i^2 = ', partial, '   pi^2/6 = ', acos(-1.0_dp)**2 / 6
        print '(a, f10.6, a, f6.1)', 'largest partial sum: ', biggest, '   broadcast value: ', parameter_value
    end if
end program collectives
```

`co_sum`, `co_max` and `co_min` replace their argument on every image with the global result (or only on `result_image=k`); `co_broadcast` copies a value from one image to all; `co_reduce` applies any user-supplied pure, associative function. Collectives operate on ordinary variables, not coarrays, and imply the needed synchronisation.

:::quiz single
After `call co_sum(x)` on 4 images, where image k had x = k beforehand, what does each image hold?
- [ ] Image 1 holds 10, the others keep their own values
- [x] Every image holds 10
- [ ] Every image holds its own value; the sum is returned separately
- [ ] Image k holds the sum of images 1..k
> Without `result_image`, a collective leaves the result on every image. With `result_image=1`, only image 1's value is defined afterwards.
:::

:::exercise A distributed dot product
Write `real(dp) function distributed_dot(x, y)` in a module `cadot` where `x` and `y` are each image's **local piece** of two long vectors (ordinary arrays, not coarrays). It must return the dot product of the **full** vectors on every image: compute the local contribution, then combine with a collective. Also write `real(dp) function distributed_norm(x)` = √(x·x) using it.

```fortran starter caf
module cadot
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    real(dp) function distributed_dot(x, y)
        real(dp), intent(in) :: x(:), y(:)
        distributed_dot = sum(x) * sum(y)
    end function distributed_dot

    real(dp) function distributed_norm(x)
        real(dp), intent(in) :: x(:)
        distributed_norm = sum(abs(x))
    end function distributed_norm
end module cadot
```

```fortran solution caf
module cadot
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    real(dp) function distributed_dot(x, y)
        real(dp), intent(in) :: x(:), y(:)
        distributed_dot = dot_product(x, y)          ! my contribution
        call co_sum(distributed_dot)                 ! sum over all images, result everywhere
    end function distributed_dot

    real(dp) function distributed_norm(x)
        real(dp), intent(in) :: x(:)
        distributed_norm = sqrt(distributed_dot(x, x))
    end function distributed_norm
end module cadot
```

```fortran tests caf
program test_cadot
    use cadot
    use check_mod
    implicit none
    real(dp) :: x(1000), y(1000)
    integer :: i, offset
    offset = (this_image() - 1) * 1000                 ! image k owns elements offset+1 .. offset+1000
    x = [(real(offset + i, dp), i = 1, 1000)]
    y = 1.0_dp
    call check_close('sum of 1..N', distributed_dot(x, y), &
                     real(1000 * num_images(), dp) * (1000 * num_images() + 1) / 2, 1.0e-9_dp)
    y = [(1.0_dp / real(offset + i, dp), i = 1, 1000)]
    call check_close('x . (1/x) = N', distributed_dot(x, y), real(1000 * num_images(), dp), 1.0e-9_dp)
    call check_close('norm of (3, 4) pieces', distributed_norm([3.0_dp, 4.0_dp]), &
                     5.0_dp * sqrt(real(num_images(), dp)), 1.0e-12_dp)
    call check_done()
end program test_cadot
```

**Line by line.** Each image computes the dot product of its own pieces, a fraction of the work; `co_sum` adds the contributions of all images and leaves the total on every image, so all images can continue with the same value (as an iterative solver needs for its convergence test). With one image, `co_sum` changes nothing and the functions reduce to the serial ones; the tests are written in terms of `num_images()` so they hold for any number of images. Because the partial sums are added in an order that depends on the number of images, results may differ in the last bits between runs on different image counts.
:::

:::exercise Balanced block decomposition
Every distributed code needs to split N items among p images (or MPI ranks) as evenly as possible. Write `subroutine block_range(k, p, n, lo, hi)` in a module `decomp` giving image k (1..p) the contiguous range lo..hi, such that the ranges of images 1..p are consecutive, cover 1..n exactly once, and differ in length by at most one. Use the formula lo = (k − 1)n/p + 1, hi = kn/p in integer arithmetic. Also write `integer function owner(i, p, n)`, the image that owns item i: the k with lo ≤ i ≤ hi (a closed formula exists, but a short search over k is fine).

```fortran starter
module decomp
    implicit none
contains
    pure subroutine block_range(k, p, n, lo, hi)
        integer, intent(in) :: k, p, n
        integer, intent(out) :: lo, hi
        lo = (k - 1) * (n / p) + 1
        hi = k * (n / p)
    end subroutine block_range

    pure integer function owner(i, p, n)
        integer, intent(in) :: i, p, n
        owner = 1 + (i - 1) / (n / p)
    end function owner
end module decomp
```

```fortran solution
module decomp
    implicit none
contains
    pure subroutine block_range(k, p, n, lo, hi)
        integer, intent(in) :: k, p, n
        integer, intent(out) :: lo, hi
        lo = (k - 1) * n / p + 1                 ! multiply first, then divide
        hi = k * n / p
    end subroutine block_range

    pure integer function owner(i, p, n)
        integer, intent(in) :: i, p, n
        integer :: lo, hi
        do owner = 1, p
            call block_range(owner, p, n, lo, hi)
            if (i >= lo .and. i <= hi) return
        end do
        owner = -1                               ! i outside 1..n
    end function owner
end module decomp
```

```fortran tests
program test_decomp
    use decomp
    use check_mod
    implicit none
    integer :: p, n, k, lo, hi, prev_hi, smallest, largest, i
    logical :: ok
    ok = .true.
    do n = 1, 50
        do p = 1, 9
            prev_hi = 0
            smallest = huge(1)
            largest = 0
            do k = 1, p
                call block_range(k, p, n, lo, hi)
                if (lo /= prev_hi + 1) ok = .false.        ! consecutive, no gaps or overlaps
                smallest = min(smallest, hi - lo + 1)
                largest = max(largest, hi - lo + 1)
                prev_hi = hi
            end do
            if (prev_hi /= n .or. largest - smallest > 1) ok = .false.
        end do
    end do
    call check('all n <= 50, p <= 9: consecutive, complete, balanced', ok)
    call block_range(3, 4, 10, lo, hi)
    call check_eq('10 items, 4 images: image 3 gets 6..7', [lo, hi], [6, 7])
    call check_eq('owner of item 7 (10 items, 4 images)', owner(7, 4, 10), 3)
    ok = .true.
    do i = 1, 100                                         ! every item lies in its owner's range
        call block_range(owner(i, 7, 100), 7, 100, lo, hi)
        if (i < lo .or. i > hi) ok = .false.
    end do
    call check('owner agrees with block_range for 100 items on 7 images', ok)
    call check_done()
end program test_decomp
```

**Line by line.** The starter computes the block size n/p first, which truncates: with n = 10 and p = 4 every image gets 2 items and items 9 and 10 belong to nobody. Multiplying before dividing, (k − 1)·n/p, spreads the remainder over the images, so sizes differ by at most one and the ranges tile 1..n exactly (for very large n, beware that k·n can overflow a default integer). `owner` searches the p ranges; the closed form is ((i − 1)·p + p − 1)/n + 1 for these blocks, but deriving it is easy to get wrong, and a test like the one here is how you'd check it. The heat-equation project uses exactly this decomposition.
:::

## 24.5 Domain decomposition and halo exchange

The standard pattern for parallel PDE solvers: split the grid into one **subdomain** per image. Each image stores its interior points plus **ghost** (halo) cells holding copies of its neighbours' boundary values. Every time step:

1. **exchange halos**: copy boundary values into the neighbours' ghost cells (here, by remote writes or reads of a coarray);
2. **synchronise** with the neighbours;
3. **update** the interior using the local stencil, now that all needed values are local.

The communication cost is proportional to the subdomain's *surface*, the computation to its *volume*, so large subdomains have a favourable ratio, and the method scales to hundreds of thousands of cores. The module project implements it in 1-D.

## 24.6 Coarrays and MPI

| | Coarrays | MPI |
|---|---|---|
| Part of the language | yes (Fortran 2008/2018) | a library (C/Fortran bindings) |
| Communication | one-sided: `x[k] = …`, implicit messages | explicit send/receive, collectives, one-sided |
| Synchronisation | `sync all`, `sync images`, events | implied by matching sends and receives, barriers |
| Ecosystem | smaller; implementations often built on MPI | huge: every cluster, every parallel library |
| Typical use | clean parallel code within Fortran projects | the standard for HPC, mixed languages, libraries |

OpenCoarrays implements coarrays on top of MPI, and the two can be mixed. Most existing large Fortran codes use MPI (Module 25); coarrays are attractive for new Fortran-only code because the parallelism is expressed in the language and checked by the compiler.

## Challenge questions

**1.** In a halo exchange, image k writes its boundary value into `ghost[k+1]` and immediately starts updating its interior, which uses its own ghost cells. What synchronisation is needed, and why isn't one `sync all` per step the best choice?

:::answer Answer
Image k must not use its own ghost values until its neighbours have written them, and a neighbour must not overwrite k's ghost cell for the next step before k has used the current value. So each step needs synchronisation between the write and the read, with exactly the images involved: `sync images([k-1, k+1])` (the neighbours). A `sync all` also works but makes every image wait for the slowest image in the whole machine at every step, which on thousands of images costs time and amplifies load imbalance; pairwise synchronisation only waits for neighbours. Events (`event post`/`event wait`) allow even finer point-to-point signalling.
:::

**2.** A program computes `total = sum(x)` locally and then `if (this_image() == 1) total = total + total[2] + total[3] + …` in a loop over all images. What's wrong with this approach on many images?

:::answer Answer
It's slow and unbalanced: image 1 performs num_images() − 1 remote reads one after another, so the cost grows linearly with the number of images while all other images wait; on 10 000 images it's a serious bottleneck. It also needs synchronisation (all images must have computed `total` before image 1 reads it, and image 1 must finish before others reuse it). The collective `co_sum` does the same with a tree-structured algorithm in O(log p) steps, synchronises correctly, and can deliver the result to every image.
:::

**3.** Why does a coarray program written for several images often still run correctly with `-fcoarray=single`, and what does such a run *not* test?

:::answer Answer
With one image, `this_image()` and `num_images()` are both 1, every remote reference `x[k]` refers to the image itself, synchronisation statements are no-ops, and collectives return their input; a program whose logic is correct for any number of images is therefore correct for one. Such a run doesn't test the parallel aspects at all: missing synchronisation (races), wrong neighbour arithmetic for k > 1, load balance and communication performance. Always test with several images (cafrun -n 2, 3, 4, including counts that don't divide the problem evenly).
:::

## Module project: a parallel heat-equation solver

**Goal.** Solve u_t = u_xx on [0, 1] with u = 0 at both ends and u(x, 0) = sin(πx) + 0.5 sin(3πx), with the explicit FTCS scheme on N = 400 interior points (Module 21's method), decomposed across images:

1. each image owns a contiguous block of points plus one ghost cell on each side, in an allocatable coarray;
2. each step, images write their edge values into their neighbours' ghost cells, synchronise with their neighbours only, then update;
3. the result is gathered and compared with the exact solution e^(−π²t) sin(πx) + 0.5 e^(−9π²t) sin(3πx) and with a serial computation.

It must work for any number of images, including numbers that don't divide N.

:::answer Full solution with line-by-line explanation
```fortran caf
program heat_coarray
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n = 400                         ! interior points in the whole domain
    real(dp), parameter :: pi = acos(-1.0_dp), t_end = 0.05_dp
    real(dp), allocatable :: u(:)[:], unew(:)
    real(dp), allocatable :: serial(:), serial_new(:)
    real(dp) :: dx, dt, r, t, x, err_exact, err_serial
    integer :: me, np, lo, hi, nloc, i, step, n_steps, gi

    me = this_image()
    np = num_images()
    lo = (me - 1) * n / np + 1                            ! my global index range, balanced to within 1
    hi = me * n / np
    nloc = hi - lo + 1
    allocate (u(0:n / np + 2)[*])                         ! same size on every image: the largest block + ghosts
    allocate (unew(nloc))

    dx = 1.0_dp / (n + 1)
    dt = 0.4_dp * dx**2                                   ! r = 0.4 < 0.5: stable
    r = dt / dx**2
    n_steps = nint(t_end / dt)

    u = 0.0_dp
    do i = 1, nloc                                        ! initial condition on my points
        x = (lo + i - 1) * dx
        u(i) = sin(pi * x) + 0.5_dp * sin(3 * pi * x)
    end do
    sync all                                              ! everyone initialised before the first exchange

    do step = 1, n_steps
        ! --- halo exchange: write my edge values into my neighbours' ghost cells
        if (me > 1) u(nloc_of(me - 1) + 1)[me - 1] = u(1)     ! my first point -> left's right ghost
        if (me < np) u(0)[me + 1] = u(nloc)                   ! my last point -> right's left ghost
        if (me == 1) u(0) = 0.0_dp                             ! physical boundaries
        if (me == np) u(nloc + 1) = 0.0_dp
        call sync_neighbours()                                 ! ghosts written before they're used
        ! --- update my interior points
        unew = u(1:nloc) + r * (u(2:nloc + 1) - 2.0_dp * u(1:nloc) + u(0:nloc - 1))
        call sync_neighbours()                                 ! neighbours have read my edges...
        u(1:nloc) = unew                                       ! ...before I overwrite them
    end do
    t = n_steps * dt

    ! --- verification: compare my points with the exact solution, then reduce
    err_exact = 0.0_dp
    do i = 1, nloc
        x = (lo + i - 1) * dx
        err_exact = max(err_exact, abs(u(i) - (exp(-pi**2 * t) * sin(pi * x) &
                                               + 0.5_dp * exp(-9 * pi**2 * t) * sin(3 * pi * x))))
    end do
    call co_max(err_exact)

    ! --- the serial reference, computed by every image for its own points
    allocate (serial(0:n + 1), serial_new(n))
    serial = 0.0_dp
    serial(1:n) = [(sin(pi * i * dx) + 0.5_dp * sin(3 * pi * i * dx), i = 1, n)]
    do step = 1, n_steps
        serial_new = serial(1:n) + r * (serial(2:n + 1) - 2.0_dp * serial(1:n) + serial(0:n - 1))
        serial(1:n) = serial_new
    end do
    err_serial = 0.0_dp
    do i = 1, nloc
        gi = lo + i - 1
        err_serial = max(err_serial, abs(u(i) - serial(gi)))
    end do
    call co_max(err_serial)

    if (me == 1) then
        print '(a, i0, a, i0, a, f7.4)', 'images: ', np, ',  steps: ', n_steps, ',  t = ', t
        print '(a, es10.3, a)', 'max error vs exact solution : ', err_exact, '  (discretisation error)'
        print '(a, es10.3, a)', 'max difference vs serial run: ', err_serial, '  (should be 0)'
    end if
contains
    integer function nloc_of(img)                         ! number of points owned by image img
        integer, intent(in) :: img
        nloc_of = img * n / np - (img - 1) * n / np
    end function nloc_of

    subroutine sync_neighbours()
        if (np == 1) return
        if (me == 1) then
            sync images(me + 1)
        else if (me == np) then
            sync images(me - 1)
        else
            sync images([me - 1, me + 1])
        end if
    end subroutine sync_neighbours
end program heat_coarray
```

**Decomposition.** Image k owns global points lo..hi with lo = (k−1)N/p + 1 and hi = kN/p in integer arithmetic, which gives blocks whose sizes differ by at most one, for any number of images p. A coarray must have the same bounds on every image, so `u` is allocated with room for the largest block plus two ghost cells; each image uses only `u(0:nloc+1)`. Allocating a coarray is a collective operation that synchronises all images.

**Halo exchange by remote writes.** Image k puts its first value into the *right* ghost cell of image k−1 (whose index depends on that image's block size, hence `nloc_of`) and its last value into the *left* ghost cell of image k+1. The physical boundaries are set by the first and last images. After `sync_neighbours`, every image's ghost cells hold its neighbours' current edge values, and the update uses only local data.

**Why two synchronisations per step.** The first ensures the ghosts are written before they're read. The second ensures a neighbour has finished reading my edge values (into its ghost cells, which happened in its own segment before the first sync, and then used them) before I overwrite `u(1:nloc)` with the new values, and before the next exchange overwrites its ghosts. Pairwise `sync images` keeps every synchronisation local, so no image waits for distant ones.

**Verification.** Each image measures the error on its own points, and `co_max` gives the global maximum on all images. The comparison with the exact solution checks the physics: the FTCS discretisation error is about 10⁻⁵ here. The comparison with a serial run checks the parallelisation: the parallel code performs exactly the same arithmetic on every point, so the difference must be **exactly 0** for any number of images. (Computing the serial reference on every image is wasteful, but it keeps the check simple.) With `-fcoarray=single` the program runs as one image; with OpenCoarrays it gives identical output, including a difference of exactly 0, with 1, 3, 4 and 7 images (try `cafrun -n 3 ./heat`, including counts that don't divide 400).

**Extensions.** Replace the two `sync images` per step by `event post`/`event wait` pairs; extend to 2-D with a p_x × p_y image grid and halo exchange on all four sides (exchanging non-contiguous columns); measure the time per step for increasing N and image counts, and observe the surface-to-volume effect on scaling.
:::
