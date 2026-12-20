---
title: MPI and GPUs
part: Part V · Performance and Parallel Computing
focus: ★★★ Core
time: 12 h
summary: Distributed-memory parallelism with MPI, the standard of high-performance computing: ranks and communicators with the mpi_f08 module; point-to-point communication (send, receive, sendrecv) and deadlock; non-blocking communication and overlapping communication with computation; collectives (broadcast, reduce, allreduce, scatter, gather); Cartesian topologies for domain decomposition; hybrid MPI + OpenMP; parallel I/O. Then GPUs: why they're fast and what they need; do concurrent offloaded with nvfortran -stdpar; OpenACC and OpenMP target directives; data movement between host and device; CUDA Fortran in brief; choosing a model. Project: the heat-equation solver of Module 24 with MPI halo exchange (verified on 1–4 ranks) and with GPU directives.
---

The largest simulations (climate, cosmology, fusion, materials) run on thousands of nodes, each with many CPU cores and, increasingly, several GPUs. Two technologies dominate: **MPI** for communication between processes on different nodes, and **GPU programming models** for the accelerators within a node. This module introduces both from a Fortran programmer's point of view.

The browser runner has neither an MPI library nor a GPU, so the MPI and GPU programs in this module are marked as not runnable here; each was compiled and tested with `mpifort`/`mpirun` (Open MPI) or `gfortran -fopenacc`. The exercises practise the underlying logic in serial code that runs anywhere.

## 25.1 MPI: processes and messages

An MPI program is started as several **processes** (ranks), typically one per core, usually on many nodes: `mpirun -n 64 ./prog`. Each has its own memory; they cooperate only by passing **messages**. Every rank runs the same program and uses its rank number to decide what to do, as with coarray images.

```fortran norun
program hello_mpi                         ! mpifort hello.f90 -o hello && mpirun -n 4 ./hello
    use mpi_f08                            ! the modern Fortran binding (MPI 3.0+)
    implicit none
    integer :: rank, nprocs
    call MPI_Init()
    call MPI_Comm_rank(MPI_COMM_WORLD, rank)       ! 0 .. nprocs-1 (note: from 0, unlike images)
    call MPI_Comm_size(MPI_COMM_WORLD, nprocs)
    print '(a, i0, a, i0)', 'hello from rank ', rank, ' of ', nprocs
    call MPI_Finalize()
end program hello_mpi
```

- Use the **`mpi_f08`** module: it provides type-checked interfaces (`type(MPI_Comm)`, `type(MPI_Datatype)`, …) and makes the error argument optional. Older codes use `use mpi` or `include 'mpif.h'`, with plain integer handles and no argument checking.
- A **communicator** (`MPI_COMM_WORLD` = all ranks) defines a group of processes that can talk to each other; ranks are numbered from **0**.
- Compile with the MPI wrapper `mpifort` (which adds the include and library paths) and start with `mpirun` or the cluster's launcher (`srun` under Slurm).

## 25.2 Point-to-point communication

`MPI_Send(buf, count, datatype, dest, tag, comm)` sends `count` elements; the matching `MPI_Recv(buf, count, datatype, source, tag, comm, status)` receives them. A classic pitfall is **deadlock**: if every rank first sends to its neighbour and then receives, and the messages are too large to be buffered, every rank waits in its send for a receive that never starts. Solutions:

- `MPI_Sendrecv`: a combined send and receive that the library schedules safely; the natural choice for halo exchanges;
- **non-blocking** calls `MPI_Isend`/`MPI_Irecv`, which return immediately with a request, followed by `MPI_Waitall`; they also let you **overlap** communication with computation (update the interior while the halos are in flight).

```fortran norun
program ring_sendrecv
    use mpi_f08
    implicit none
    integer :: rank, nprocs, left, right, received
    call MPI_Init()
    call MPI_Comm_rank(MPI_COMM_WORLD, rank)
    call MPI_Comm_size(MPI_COMM_WORLD, nprocs)
    right = modulo(rank + 1, nprocs)
    left = modulo(rank - 1, nprocs)
    ! send my rank to the right, receive from the left: deadlock-free in one call
    call MPI_Sendrecv(rank, 1, MPI_INTEGER, right, 0, &
                      received, 1, MPI_INTEGER, left, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
    print '(a, i0, a, i0)', 'rank ', rank, ' received ', received
    call MPI_Finalize()
end program ring_sendrecv
```

## 25.3 Collectives

Operations involving all ranks of a communicator are **collectives**; every rank must call them, in the same order:

| Call | Effect |
|---|---|
| `MPI_Bcast(buf, n, type, root, comm)` | copy root's buffer to all ranks |
| `MPI_Reduce(send, recv, n, type, op, root, comm)` | combine (`MPI_SUM`, `MPI_MAX`, …) onto root |
| `MPI_Allreduce(send, recv, n, type, op, comm)` | combine, result on every rank (dot products, norms, convergence tests) |
| `MPI_Scatter` / `MPI_Gather` | distribute / collect equal pieces |
| `MPI_Scatterv` / `MPI_Gatherv` | the same with pieces of different sizes |
| `MPI_Allgather`, `MPI_Alltoall` | everyone gets everything / personalised exchange (used in parallel FFTs) |
| `MPI_Barrier(comm)` | wait for all (rarely needed in correct code) |

```fortran norun
program allreduce_pi
    use mpi_f08
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n = 10000000
    integer :: rank, nprocs, i
    real(dp) :: h, local, pi
    call MPI_Init()
    call MPI_Comm_rank(MPI_COMM_WORLD, rank)
    call MPI_Comm_size(MPI_COMM_WORLD, nprocs)
    h = 1.0_dp / n
    local = 0.0_dp
    do i = rank + 1, n, nprocs                     ! a cyclic distribution of the intervals
        local = local + 4.0_dp / (1.0_dp + ((i - 0.5_dp) * h)**2)
    end do
    call MPI_Allreduce(local * h, pi, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD)
    if (rank == 0) print '(a, f18.15)', 'pi = ', pi
    call MPI_Finalize()
end program allreduce_pi
```

**Cartesian topologies** (`MPI_Cart_create`, `MPI_Cart_shift`) arrange ranks in a 1-, 2- or 3-D grid, possibly periodic, and return each rank's neighbours: exactly what a domain-decomposed PDE solver needs. **Derived datatypes** (`MPI_Type_vector` for a strided column, `MPI_Type_create_subarray` for a block) describe non-contiguous data so that halos can be sent without packing them by hand. **MPI-IO** (and libraries built on it: parallel HDF5, NetCDF-4, ADIOS2) lets all ranks write their parts of one shared file.

**Hybrid MPI + OpenMP**: one MPI rank per node or per socket, OpenMP threads within it. This reduces the number of messages and memory duplication on many-core nodes. Initialise with `MPI_Init_thread` and request the thread support level you need.

:::quiz multi
Which statements about MPI are correct?
- [x] Each MPI process has its own private memory; data is shared only by sending messages
- [x] If every rank calls a blocking `MPI_Send` to its right neighbour before calling `MPI_Recv`, the program can deadlock for large messages
- [ ] `MPI_Reduce` leaves the result on every rank
- [x] Every rank of the communicator must call a collective operation
- [ ] MPI ranks are numbered from 1, like coarray images
> `MPI_Reduce` puts the result on the root only; `MPI_Allreduce` puts it everywhere. Ranks are numbered from 0.
:::

:::exercise Scatter a global array with halo cells
Domain-decomposed codes start by distributing a global array among ranks, each receiving its block plus one **ghost cell** on each side containing its neighbours' edge values (periodic boundaries). Write the serial routine that computes what rank `r` (0-based, of `p` ranks) should receive: `subroutine local_with_halo(global, r, p, loc)` in a module `halo`, with `real(dp), allocatable, intent(out) :: loc(:)`, where the global array has n elements, rank r owns the block r·n/p + 1 .. (r+1)·n/p (integer division, Module 24's balanced decomposition with 0-based ranks), and `loc` has bounds `0:m+1` where m is the block size: `loc(1:m)` is the block, `loc(0)` the element before it and `loc(m+1)` the element after it, wrapping around the ends of the global array.

```fortran starter
module halo
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine local_with_halo(global, r, p, loc)
        real(dp), intent(in) :: global(:)
        integer, intent(in) :: r, p
        real(dp), allocatable, intent(out) :: loc(:)
        allocate (loc(size(global) / p + 2))
        loc = global(1:size(loc))
        if (r < 0) loc = 0.0_dp
    end subroutine local_with_halo
end module halo
```

```fortran solution
module halo
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine local_with_halo(global, r, p, loc)
        real(dp), intent(in) :: global(:)
        integer, intent(in) :: r, p
        real(dp), allocatable, intent(out) :: loc(:)
        integer :: n, lo, hi, m
        n = size(global)
        lo = r * n / p + 1
        hi = (r + 1) * n / p
        m = hi - lo + 1
        allocate (loc(0:m + 1))
        loc(1:m) = global(lo:hi)
        loc(0) = global(modulo(lo - 2, n) + 1)          ! element lo-1, wrapping to n
        loc(m + 1) = global(modulo(hi, n) + 1)          ! element hi+1, wrapping to 1
    end subroutine local_with_halo
end module halo
```

```fortran tests
program test_halo
    use halo
    use check_mod
    implicit none
    real(dp) :: g(10)
    real(dp), allocatable :: loc(:)
    integer :: i, r, total
    g = [(real(i, dp), i = 1, 10)]
    call local_with_halo(g, 0, 3, loc)                  ! 10 items, 3 ranks: blocks 1..3, 4..6, 7..10
    call check_eq('rank 0 lower bound is 0', lbound(loc, 1), 0)
    call check_close('rank 0: ghost 10, block 1..3, ghost 4', loc, [10.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp], 0.0_dp)
    call local_with_halo(g, 2, 3, loc)
    call check_close('rank 2: ghost 6, block 7..10, ghost 1', loc, &
                     [6.0_dp, 7.0_dp, 8.0_dp, 9.0_dp, 10.0_dp, 1.0_dp], 0.0_dp)
    call local_with_halo(g, 0, 1, loc)
    call check_close('single rank: its own ends are its ghosts', [loc(0), loc(11)], [10.0_dp, 1.0_dp], 0.0_dp)
    total = 0
    do r = 0, 6
        call local_with_halo(g, r, 7, loc)
        total = total + size(loc) - 2
    end do
    call check_eq('7 ranks own all 10 elements between them', total, 10)
    call check_done()
end program test_halo
```

**Line by line.** With 0-based ranks, rank r owns global indices r·n/p + 1 to (r+1)·n/p, the same balanced split as Module 24 with k = r + 1. The block is copied into `loc(1:m)`; the ghosts are the global neighbours of the first and last owned elements, with `modulo` providing the periodic wrap: the element before index 1 is index n, and the element after n is 1. Allocating `loc(0:m+1)` makes the halo cells addressable as indices 0 and m + 1, so a stencil `loc(i-1) + loc(i+1)` works for every owned i without special cases. This is a subroutine rather than a function on purpose: the result of a function reference behaves like an expression with lower bound 1, so `loc = f(…)` would give `loc` the bounds 1:m+2 and the halo indexing would silently shift. An `allocatable, intent(out)` argument keeps the bounds it was allocated with. In an MPI program, rank 0 would compute these pieces and send them with `MPI_Scatterv`, or each rank would receive its block and then exchange halos with `MPI_Sendrecv`.
:::

## 25.4 GPUs

A GPU has thousands of simple cores and very high memory bandwidth (1–5 TB/s versus ~0.3 TB/s for a CPU socket). It's fast on **massively data-parallel** work: the same operation on millions of independent elements, such as array updates, stencils, dense linear algebra and particle forces. It needs:

- **enough parallelism**: at least tens of thousands of independent iterations;
- **data on the device**: the GPU has its own memory, and copying data across the PCIe or NVLink bus is slow compared with computing on it. Keep data on the GPU for the whole computation and move results back rarely;
- **regular, coalesced memory access**: neighbouring threads reading neighbouring addresses (in Fortran, the first index).

Fortran has several ways to program GPUs:

| Model | How | Compilers |
|---|---|---|
| `do concurrent` (standard Fortran) | loops marked as having independent iterations; compiler offloads them | nvfortran `-stdpar=gpu`; Intel ifx `-fopenmp-target-do-concurrent`; others in progress |
| **OpenACC** | directives `!$acc parallel loop`, data regions | nvfortran, gfortran (`-fopenacc`, offloading if configured), HPE Cray |
| **OpenMP target offload** | `!$omp target teams distribute parallel do`, `map` clauses | ifx, nvfortran, gfortran, AMD flang, Cray |
| **CUDA Fortran** | kernels with `attributes(global)`, launched with `<<<blocks, threads>>>` | nvfortran (NVIDIA GPUs only) |

### do concurrent

The most portable approach is standard Fortran: a `do concurrent` loop asserts that its iterations are independent, which lets a compiler vectorise it, run it on several threads, or offload it to a GPU:

```fortran
program do_concurrent_demo
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n = 2000000
    real(dp), allocatable :: x(:), y(:)
    integer :: i
    allocate (x(n), y(n))
    do concurrent (i = 1:n)
        x(i) = real(i, dp) / n
    end do
    do concurrent (i = 1:n)                    ! with nvfortran -stdpar=gpu this runs on the GPU
        y(i) = sqrt(x(i)) * exp(-x(i))
    end do
    print '(a, f12.8)', 'sum = ', sum(y) / n
end program do_concurrent_demo
```

With nvfortran's `-stdpar=gpu`, arrays are moved to and from the GPU automatically using unified memory. Fortran 2018 added **locality specifiers** (`local(t)`, `shared(a)`, `default(none)`) and Fortran 2023 a `reduce(+:s)` clause, so that temporaries and reductions can be expressed safely; compiler support is still being completed, so check yours. (gfortran 13 rejects them; recent nvfortran and ifx accept them.)

### OpenACC and OpenMP offload

Directives give more control, especially over **data movement**. The same update in OpenACC and in OpenMP:

```fortran norun
!$acc data copyin(x) copyout(y)                    ! move x to the GPU once, y back at the end
do step = 1, n_steps
    !$acc parallel loop
    do i = 1, n
        y(i) = sqrt(x(i)) * exp(-x(i))
    end do
end do
!$acc end data

!$omp target data map(to: x) map(from: y)          ! the OpenMP equivalent
do step = 1, n_steps
    !$omp target teams distribute parallel do
    do i = 1, n
        y(i) = sqrt(x(i)) * exp(-x(i))
    end do
end do
!$omp end target data
```

The **data region** is what makes GPU codes fast: without it, every kernel would copy x to the GPU and y back, and the transfers would dominate the run time.

:::quiz single
A time loop runs 10 000 steps, each launching one OpenACC kernel on arrays of 1 GB. Without a data region, each kernel copies its arrays to the GPU and back. With PCIe at 25 GB/s, roughly how much time goes into transfers alone?
- [ ] About 0.08 s
- [ ] About 8 s
- [x] About 800 s
- [ ] None: the GPU reads host memory directly at full speed
> Each step moves about 2 GB (to the device and back): 2 GB / 25 GB/s = 0.08 s per step, times 10 000 steps = 800 s, probably far more than the computation. A data region around the loop reduces this to two transfers in total, 0.08 s.
:::

### CUDA Fortran

NVIDIA's CUDA Fortran exposes the GPU directly: device arrays (`real, device :: x_d(n)`), kernels (`attributes(global) subroutine`) launched with `<<<grid, block>>>`, and explicit thread indices. It gives the most control and the best access to CUDA libraries (cuBLAS, cuFFT, cuSOLVER), at the cost of portability: it runs only with nvfortran on NVIDIA GPUs. For new codes, `do concurrent` or directives are usually the better starting point.

:::exercise Make a stencil safe for do concurrent
Every iteration of a `do concurrent` loop must be independent: no iteration may read a value that another iteration writes. The starter applies one smoothing pass u(i) ← (u(i−1) + 2u(i) + u(i+1))/4 **in place**, so each iteration reads a neighbour that may already have been overwritten: the result depends on the order of execution, which is invalid in `do concurrent` (and wrong for a Jacobi-type smoother). Rewrite `smooth(u)` in the module `smoothing_dc` to read only the old values (use a copy) so that the loop is legal, with the two end values left unchanged.

```fortran starter
module smoothing_dc
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine smooth(u)
        real(dp), intent(inout) :: u(:)
        integer :: i
        do i = 2, size(u) - 1                   ! sequential and in place: order-dependent
            u(i) = (u(i - 1) + 2.0_dp * u(i) + u(i + 1)) / 4.0_dp
        end do
    end subroutine smooth
end module smoothing_dc
```

```fortran solution
module smoothing_dc
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine smooth(u)
        real(dp), intent(inout) :: u(:)
        real(dp) :: old(size(u))
        integer :: i
        old = u                                  ! read only old values: iterations are independent
        do concurrent (i = 2:size(u) - 1)
            u(i) = (old(i - 1) + 2.0_dp * old(i) + old(i + 1)) / 4.0_dp
        end do
    end subroutine smooth
end module smoothing_dc
```

```fortran tests
program test_smoothing_dc
    use smoothing_dc
    use check_mod
    implicit none
    real(dp) :: u(5), v(7)
    integer :: i
    u = [0.0_dp, 0.0_dp, 4.0_dp, 0.0_dp, 0.0_dp]
    call smooth(u)
    call check_close('a spike spreads symmetrically', u, [0.0_dp, 1.0_dp, 2.0_dp, 1.0_dp, 0.0_dp], 1.0e-15_dp)
    v = [(real(i, dp), i = 1, 7)]
    call smooth(v)
    call check_close('a linear function is unchanged', v, [(real(i, dp), i = 1, 7)], 1.0e-14_dp)
    u = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
    call smooth(u)
    call check_close('only the first neighbour feels the boundary', u, &
                     [1.0_dp, 0.25_dp, 0.0_dp, 0.0_dp, 0.0_dp], 1.0e-15_dp)
    call check_done()
end program test_smoothing_dc
```

**Line by line.** In the starter, iteration i reads u(i−1), which iteration i−1 has just overwritten; a spike at position 3 then smears asymmetrically to the right (the test with the spike catches this). The fix keeps a copy of the old values and reads only from it, so every iteration's inputs are fixed before the loop starts: the iterations can run in any order or all at once, which is exactly what `do concurrent` promises the compiler and what a GPU needs. The price is a temporary array; on a GPU you'd keep two arrays and swap their roles each step instead of copying.
:::

## Challenge questions

**1.** A GPU version of a solver is slower than the CPU version, although the kernels themselves run 20× faster. What is the most likely cause?

:::answer Answer
Data movement between host and device. If arrays are copied to the GPU before each kernel and back afterwards (the default when no data region is declared, or when the CPU touches the arrays between kernels, for output or boundary conditions), the transfers over PCIe (~25 GB/s) can easily cost more than the computation saves. The fix is to create the arrays on the device once (an OpenACC/OpenMP data region spanning the time loop), move boundary conditions and diagnostics onto the GPU too, and copy results back only when needed. Profilers (Nsight Systems, rocprof) show the transfers on a timeline.
:::

**2.** Why do MPI programs typically use non-blocking communication for halo exchanges in production, rather than `MPI_Sendrecv`?

:::answer Answer
To overlap communication with computation. With `MPI_Isend`/`MPI_Irecv`, a rank can post its halo exchanges, update the interior points (which don't need halo data) while the messages travel, then wait for completion and update the boundary points. If the interior work takes longer than the communication, the communication cost is hidden almost entirely, which improves scaling on large core counts. Non-blocking calls also avoid ordering constraints and deadlocks when exchanging with many neighbours (e.g. 26 in 3-D).
:::

**3.** When would you choose MPI, coarrays, OpenMP, or GPU offload for a new Fortran simulation code?

:::answer Answer
They answer different questions and are often combined. Within one node: OpenMP for multi-core CPUs (or `do concurrent`), and GPU offload (`do concurrent`, OpenACC or OpenMP target) when the node has GPUs and the algorithm is massively data-parallel. Across nodes: MPI, the universal standard with the richest ecosystem (parallel I/O, solvers such as PETSc and Trilinos, FFT libraries), or coarrays for Fortran-only codes that value language-level expressiveness. A typical modern design: MPI between nodes (or GPUs), with each rank driving one GPU or a team of OpenMP threads, and the numerical kernels written in standard Fortran so that compilers can target several architectures.
:::

## Module project: the heat equation with MPI and on a GPU

**Goal.** Port Module 24's 1-D heat-equation solver to MPI: each rank owns a block of points plus two ghost cells; halos are exchanged with `MPI_Sendrecv` using `MPI_PROC_NULL` at the physical boundaries; the global error is obtained with `MPI_Allreduce`. Then show the same time step for a GPU with OpenACC.

:::answer Full solution with line-by-line explanation
```fortran norun
program heat_mpi                     ! mpifort -O2 heat_mpi.f90 -o heat_mpi && mpirun -n 4 ./heat_mpi
    use mpi_f08
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n = 400
    real(dp), parameter :: pi = acos(-1.0_dp), t_end = 0.05_dp
    real(dp), allocatable :: u(:), unew(:)
    real(dp) :: dx, dt, r, t, x, err_local, err
    integer :: rank, nprocs, lo, hi, m, i, step, n_steps, left, right

    call MPI_Init()
    call MPI_Comm_rank(MPI_COMM_WORLD, rank)
    call MPI_Comm_size(MPI_COMM_WORLD, nprocs)
    lo = rank * n / nprocs + 1                       ! balanced block, 0-based ranks
    hi = (rank + 1) * n / nprocs
    m = hi - lo + 1
    allocate (u(0:m + 1), unew(m))
    left = merge(MPI_PROC_NULL, rank - 1, rank == 0)              ! no neighbour: a null process
    right = merge(MPI_PROC_NULL, rank + 1, rank == nprocs - 1)

    dx = 1.0_dp / (n + 1)
    dt = 0.4_dp * dx**2
    r = dt / dx**2
    n_steps = nint(t_end / dt)
    u = 0.0_dp                                       ! ghost cells at the physical ends stay 0
    do i = 1, m
        x = (lo + i - 1) * dx
        u(i) = sin(pi * x) + 0.5_dp * sin(3 * pi * x)
    end do

    do step = 1, n_steps
        ! send my last point to the right, receive my left ghost from the left
        call MPI_Sendrecv(u(m), 1, MPI_DOUBLE_PRECISION, right, 1, &
                          u(0), 1, MPI_DOUBLE_PRECISION, left, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
        ! send my first point to the left, receive my right ghost from the right
        call MPI_Sendrecv(u(1), 1, MPI_DOUBLE_PRECISION, left, 2, &
                          u(m + 1), 1, MPI_DOUBLE_PRECISION, right, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE)
        unew = u(1:m) + r * (u(2:m + 1) - 2.0_dp * u(1:m) + u(0:m - 1))
        u(1:m) = unew
    end do
    t = n_steps * dt

    err_local = 0.0_dp
    do i = 1, m
        x = (lo + i - 1) * dx
        err_local = max(err_local, abs(u(i) - (exp(-pi**2 * t) * sin(pi * x) &
                                               + 0.5_dp * exp(-9 * pi**2 * t) * sin(3 * pi * x))))
    end do
    call MPI_Allreduce(err_local, err, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD)
    if (rank == 0) print '(a, i0, a, i0, a, es10.3)', 'ranks: ', nprocs, ', steps: ', n_steps, &
                                                     ', max error vs exact: ', err
    call MPI_Finalize()
end program heat_mpi
```

Compiled with `mpifort` and run with `mpirun -n 1`, `-n 3` and `-n 4`, it prints the same maximum error, 2.872 × 10⁻⁶, as the serial and coarray versions, for every number of ranks.

**Decomposition.** Exactly as in the exercise of section 25.3: rank r owns indices r·n/p + 1 to (r + 1)·n/p, stored in `u(1:m)`, with ghosts `u(0)` and `u(m+1)`.

**Halo exchange.** Each step needs two exchanges: values flowing right (my last point becomes my right neighbour's left ghost) and values flowing left. `MPI_Sendrecv` pairs every send with a receive, so the exchange can't deadlock however many ranks there are. At the physical boundaries the neighbour is `MPI_PROC_NULL`: a send to it is skipped and a receive from it returns immediately without changing the buffer, so the boundary ghosts keep their value 0 (the Dirichlet condition) with no special-case code. The tags (1 and 2) distinguish the two directions.

**Global result.** Each rank measures the error on its own points; `MPI_Allreduce` with `MPI_MAX` combines them (here only rank 0 prints, but every rank has the value, as a convergence test would need).

**Compared with coarrays.** The structure is the same as Module 24's project. MPI makes the messages explicit (`MPI_Sendrecv` both moves data and synchronises the pair), whereas coarrays express the same exchange as remote assignments plus `sync images`. MPI ranks are 0-based; images are 1-based.

**The GPU version.** On a node with a GPU, the time loop becomes:

```fortran norun
!$acc data copy(u) create(unew)                   ! u to the GPU once; unew only lives there
do step = 1, n_steps
    !$acc parallel loop
    do i = 1, m
        unew(i) = u(i) + r * (u(i + 1) - 2.0_dp * u(i) + u(i - 1))
    end do
    !$acc parallel loop
    do i = 1, m
        u(i) = unew(i)
    end do
end do
!$acc end data                                     ! u copied back once, at the end
```

The data region keeps both arrays on the GPU for all the steps, so only two transfers happen in the whole run. (For a single GPU there are no halos to exchange; with MPI and several GPUs, the ghost values are updated on the host with `!$acc update self(u(1:1), u(m:m))` before the `MPI_Sendrecv` calls and pushed back with `!$acc update device(u(0:0), u(m+1:m+1))` afterwards, or, with CUDA-aware MPI, sent directly from GPU memory using `!$acc host_data use_device(u)`.) The same loop compiled with `gfortran -fopenacc` and no GPU runs on the CPU and gives identical results, a convenient way to test directive code without a GPU.

**Extensions.** Replace the two `MPI_Sendrecv` calls with `MPI_Irecv`/`MPI_Isend`, update the interior points while the messages travel, then `MPI_Waitall` and update the two edge points; extend to 2-D with `MPI_Cart_create` and an `MPI_Type_vector` for the non-contiguous halo rows; time the code on 1–16 ranks for n = 10⁶ and plot the parallel efficiency.
:::
