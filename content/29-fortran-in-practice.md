---
title: Fortran in Practice
part: Part VI · Capstones and Practice
focus: ★★☆ Important
time: 6 h
summary: The working Fortran programmer's world. Compilers (gfortran, Intel ifx, NVIDIA nvfortran, LLVM flang, Cray, NAG, LFortran) and how to use several; the fortran-lang community, the standard library (stdlib) and the package manager; style guides and code review; documentation with FORD; scientific libraries worth knowing (LAPACK, FFTW, PETSc, SUNDIALS, HDF5, NetCDF); reproducibility and provenance (compiler_version, compiler_options, git hashes, input echoing); command-line arguments and environment variables; reading large legacy and modern codes; where to go next. Project: a small production-style simulation program with command-line options, a namelist input, logging, provenance, timing, checkpoints and CSV output.
---

Knowing the language is half the job. The other half is working well in the real ecosystem: choosing compilers and libraries, writing code others can read and build on, making results reproducible, and finding your way in large existing codes. This last module collects that practical knowledge and ends with a program that brings many of the course's techniques together.

## 29.1 Compilers

| Compiler | Notes |
|---|---|
| **gfortran** (GCC) | free, everywhere, very good standards support; the reference for this course |
| **Intel ifx** (oneAPI) | free; LLVM-based successor of ifort; strong optimisation on Intel CPUs, OpenMP offload to Intel GPUs, coarrays built in |
| **NVIDIA nvfortran** (HPC SDK) | free; successor of PGI; OpenACC, CUDA Fortran, `do concurrent` on NVIDIA GPUs |
| **LLVM flang** | free; the new LLVM Fortran front end (flang-new), maturing quickly; basis of AMD's and Arm's compilers |
| **HPE Cray** (ftn) | on Cray supercomputers; excellent optimisation and diagnostics |
| **NAG** | commercial; exceptionally strict checking, the best "bug finder" |
| **LFortran** | interactive (Jupyter) and fast compilation, in development |

Build and test with **at least two compilers**: each catches different errors and non-standard code, and a code that only works with one compiler is fragile. Use the strict standard flag of each (`-std=f2018` with gfortran, `-stand f18` with ifx).

## 29.2 Community, standard library and packages

The **fortran-lang** community (fortran-lang.org, discourse.fortran-lang.org) has revitalised the ecosystem since 2020:

- **stdlib**: a community standard library: sorting, statistics, linear algebra wrappers, strings, hash maps, I/O helpers, random numbers, special functions, logging;
- **fpm**, the package manager (Module 19), with a registry of packages;
- **test-drive** for testing, **FORD** for documentation, **fprettify** for formatting, **fortls** (a language server for editor support in VS Code, Vim, Emacs).

## 29.3 Style and code review

Consistent style matters more than which style. Widely used conventions:

- free form, lower-case keywords, 4-space indentation, lines well under 132 characters;
- `implicit none` everywhere (it's redundant inside modules' procedures, but harmless at module level);
- one module per file, named like the file; `private` by default; `use …, only:`;
- `intent` on every dummy argument; `pure`/`elemental` where possible;
- a kind parameter (`dp`, `wp`) for all reals; never `real*8` or `double precision` in new code;
- named constants instead of magic numbers; meaningful names (`n_atoms`, not `na`);
- no global mutable state unless essential; no `goto`, no `common`, no `equivalence`.

A **code review checklist** for numerical code adds: Are array bounds and loop orders right (first index innermost)? Are all variables initialised? Are reals compared with tolerances? Are units documented? Are there tests, and do they check convergence rates or conservation laws? Is the precision adequate (Module 14)?

**Documentation**: write doc comments in the FORD style (`!!` after a declaration, `!>` before it) and generate a browsable website with call graphs:

```fortran norun
!> Solve the 1-D Poisson equation -u'' = f with homogeneous Dirichlet boundaries.
!>
!> Uses the Thomas algorithm on the standard three-point stencil (second order).
pure function solve_poisson_1d(f, h) result(u)
    real(dp), intent(in) :: f(:)    !! source term at the interior points
    real(dp), intent(in) :: h       !! grid spacing
    real(dp) :: u(size(f))          !! solution at the interior points
    ...
end function solve_poisson_1d
```

## 29.4 Libraries worth knowing

| Need | Library |
|---|---|
| Dense linear algebra | BLAS and LAPACK (OpenBLAS, MKL, BLIS), ScaLAPACK for distributed memory |
| Sparse systems, nonlinear solvers, time steppers | PETSc (with a Fortran interface), Trilinos, hypre (multigrid) |
| ODE and DAE integration | SUNDIALS (CVODE, IDA, ARKODE; Fortran 2003 interfaces), ODEPACK |
| FFTs | FFTW (Fortran 2003 interface), MKL DFTI, heFFTe (distributed) |
| Scientific file formats | HDF5 and NetCDF (Fortran APIs; parallel I/O with MPI) |
| Special functions, quadrature | stdlib, SLATEC, QUADPACK |
| Random numbers | stdlib, or your own well-tested generator (Module 18) |

**HDF5** deserves a word, as promised in Module 13: it stores named, typed, multi-dimensional datasets with attributes in a self-describing, portable binary file, readable from Python (h5py), Julia, MATLAB and C. A simulation that writes HDF5 can be analysed by anyone without knowing its internal layout:

```fortran norun
use hdf5                                        ! link with -lhdf5_fortran -lhdf5
integer(hid_t) :: file_id, space_id, dset_id
integer :: err
call h5open_f(err)
call h5fcreate_f('results.h5', H5F_ACC_TRUNC_F, file_id, err)
call h5screate_simple_f(2, int(shape(temperature), hsize_t), space_id, err)
call h5dcreate_f(file_id, 'temperature', H5T_NATIVE_DOUBLE, space_id, dset_id, err)
call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, temperature, int(shape(temperature), hsize_t), err)
call h5dclose_f(dset_id, err)
call h5sclose_f(space_id, err)
call h5fclose_f(file_id, err)
call h5close_f(err)
```

:::quiz single
You need a sparse linear solver with multigrid preconditioning for a 3-D finite-volume code running on 1000 MPI ranks. What's the sensible choice?
- [ ] Write a new parallel multigrid solver from scratch
- [x] Use a library such as PETSc or hypre through its Fortran interface
- [ ] Use LAPACK's dense solver `dgesv` on each rank
- [ ] Gather the matrix on rank 0 and solve it there
> Robust, scalable parallel sparse solvers take years to develop and tune; PETSc and hypre provide them (including algebraic multigrid) with Fortran interfaces. Dense LAPACK solvers or gathering to one rank don't scale to large sparse systems.
:::

## 29.5 Reproducibility and provenance

A number in a paper should be traceable to the exact code, input, compiler and options that produced it. Cheap habits that make this possible:

- record the **compiler and options** with the intrinsics `compiler_version()` and `compiler_options()` from `iso_fortran_env`;
- record the **code version**: the git commit hash, inserted at build time (e.g. `-DGIT_HASH=…` with the preprocessor, or a generated `version.f90`);
- **echo all input parameters** (a namelist `write` does this in one line, Module 13) and the random seed;
- record the date, host and number of threads/processes;
- keep inputs, outputs and the run script together, under version control or in a data repository.

```fortran
program provenance
    use, intrinsic :: iso_fortran_env, only: compiler_version, compiler_options
    implicit none
    character(len=8) :: date
    character(len=10) :: time
    call date_and_time(date, time)
    print '(a)', 'compiled with: ' // compiler_version()
    print '(a)', 'options:       ' // compiler_options()
    print '(a)', 'run started:   ' // date(1:4) // '-' // date(5:6) // '-' // date(7:8) // ' ' // &
                 time(1:2) // ':' // time(3:4) // ':' // time(5:6)
end program provenance
```

:::exercise A provenance header for output files
Write `function provenance_header(params) result(header)` in a module `provenance_mod` that returns a deferred-length string of exactly three lines, each starting with `# ` (a comment in CSV and most plotting tools), separated by `new_line('a')` and with no newline after the last:

```text
# compiler: <compiler_version()>
# options: <compiler_options()>
# parameters: <params>
```

so that a program can write it at the top of every output file.

```fortran starter
module provenance_mod
    implicit none
contains
    function provenance_header(params) result(header)
        character(len=*), intent(in) :: params
        character(len=:), allocatable :: header
        header = 'params: ' // params
    end function provenance_header
end module provenance_mod
```

```fortran solution
module provenance_mod
    use, intrinsic :: iso_fortran_env, only: compiler_version, compiler_options
    implicit none
contains
    function provenance_header(params) result(header)
        character(len=*), intent(in) :: params
        character(len=:), allocatable :: header
        character(len=1) :: nl
        nl = new_line('a')
        header = '# compiler: ' // compiler_version() // nl // &
                 '# options: ' // compiler_options() // nl // &
                 '# parameters: ' // params
    end function provenance_header
end module provenance_mod
```

```fortran tests
program test_provenance
    use provenance_mod
    use check_mod
    implicit none
    character(len=:), allocatable :: h
    integer :: i, n_lines
    h = provenance_header('n=63, dt=1e-4')
    n_lines = 1
    do i = 1, len(h)
        if (h(i:i) == new_line('a')) n_lines = n_lines + 1
    end do
    call check_eq('three lines', n_lines, 3)
    call check('starts with "# compiler: "', index(h, '# compiler: ') == 1)
    call check('names the compiler (GCC)', index(h, 'GCC') > 0)
    call check('contains the options line', index(h, new_line('a') // '# options: ') > 0)
    call check('ends with the parameters', index(h, '# parameters: n=63, dt=1e-4') == len(h) - 26)
    call check_done()
end program test_provenance
```

**Line by line.** `compiler_version()` and `compiler_options()` (Fortran 2008, `iso_fortran_env`) return strings describing the compiler and the exact flags used to compile the program unit. Concatenating with `new_line('a')`, the processor's newline character, builds a multi-line string that `write (u, '(a)') header` prints as three lines. Prefixing each with `# ` makes it a comment line that pandas, gnuplot and NumPy's `loadtxt` skip automatically, so the data file stays readable by tools while recording how it was made.
:::

## 29.6 Command-line arguments and the environment

Programs often take their input file name or a few options from the command line:

- `command_argument_count()` returns the number of arguments;
- `call get_command_argument(i, value, length, status)` returns argument i (0 is the program name);
- `call get_environment_variable(name, value, length, status)` reads an environment variable (e.g. `OMP_NUM_THREADS`, a scratch directory);
- `call execute_command_line(cmd, exitstat=…)` runs a shell command (use sparingly).

:::exercise Parse --key=value options
Programs commonly accept options like `--steps=1000 --dt=0.01 --output=run.csv`. Write `subroutine parse_option(arg, key, value, ok)` in a module `cli` that splits one argument of the form `--key=value` into `key` and `value` (deferred-length strings, `intent(out)`), setting `ok = .false.` if the argument doesn't start with `--` or has no `=` or an empty key. Also write `logical function get_real_option(args, key, value)` that searches an array of argument strings for `--key=…` and reads its value as a real (returning `.false.` if absent or not a number).

```fortran starter
module cli
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine parse_option(arg, key, value, ok)
        character(len=*), intent(in) :: arg
        character(len=:), allocatable, intent(out) :: key, value
        logical, intent(out) :: ok
        key = arg
        value = ''
        ok = .true.
    end subroutine parse_option

    logical function get_real_option(args, key, value)
        character(len=*), intent(in) :: args(:), key
        real(dp), intent(out) :: value
        value = 0.0_dp
        get_real_option = size(args) > 0 .and. len(key) > 0
    end function get_real_option
end module cli
```

```fortran solution
module cli
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine parse_option(arg, key, value, ok)
        character(len=*), intent(in) :: arg
        character(len=:), allocatable, intent(out) :: key, value
        logical, intent(out) :: ok
        integer :: eq
        character(len=:), allocatable :: a
        a = trim(adjustl(arg))
        key = ''
        value = ''
        ok = .false.
        if (len(a) < 4) return                   ! shortest valid form: --k=
        if (a(1:2) /= '--') return
        eq = index(a, '=')
        if (eq <= 3) return                       ! no '=' or an empty key
        key = a(3:eq - 1)
        value = a(eq + 1:)
        ok = .true.
    end subroutine parse_option

    logical function get_real_option(args, key, value)
        character(len=*), intent(in) :: args(:), key
        real(dp), intent(out) :: value
        character(len=:), allocatable :: k, v
        logical :: ok
        integer :: i, ios
        value = 0.0_dp
        get_real_option = .false.
        do i = 1, size(args)
            call parse_option(args(i), k, v, ok)
            if (.not. ok) cycle
            if (k /= key) cycle
            if (len(v) == 0) return
            read (v, *, iostat=ios) value
            get_real_option = ios == 0
            if (.not. get_real_option) value = 0.0_dp
            return
        end do
    end function get_real_option
end module cli
```

```fortran tests
program test_cli
    use cli
    use check_mod
    implicit none
    character(len=:), allocatable :: k, v
    character(len=20) :: args(4)
    logical :: ok
    real(dp) :: x
    call parse_option('--steps=1000', k, v, ok)
    call check('parsed', ok)
    call check_eq('key', k, 'steps')
    call check_eq('value', v, '1000')
    call parse_option('--output=run.csv', k, v, ok)
    call check_eq('value with a dot', v, 'run.csv')
    call parse_option('-steps=1', k, v, ok)
    call check('single dash rejected', .not. ok)
    call parse_option('--=5', k, v, ok)
    call check('empty key rejected', .not. ok)
    args = [character(len=20) :: '--steps=1000', '--dt=0.005', '--mode=fast', '--tol=abc']
    call check('dt found', get_real_option(args, 'dt', x))
    call check_close('dt value', x, 0.005_dp, 1.0e-15_dp)
    call check('missing option', .not. get_real_option(args, 'kappa', x))
    call check('non-numeric value rejected', .not. get_real_option(args, 'tol', x))
    call check_done()
end program test_cli
```

**Line by line.** The argument is trimmed and left-adjusted (arguments arrive in fixed-length buffers, often padded with blanks). The checks happen in order: minimum length, the `--` prefix, and an `=` after at least one key character; `index` finds the first `=`, so values may themselves contain `=`. `get_real_option` reuses `parse_option` and converts with an internal `read` and `iostat` (Module 7), so a malformed number is reported, not fatal. In a real program the `args` array would be filled with `get_command_argument` in a loop over `command_argument_count()`.
:::

## 29.7 Reading large codes

Sooner or later you'll work on a code with 10⁵–10⁶ lines written by dozens of people over decades. Strategies that help:

- **Build it and run the tests first**, with all checks on. Make sure you can reproduce known results before changing anything.
- **Find the main loop** (time stepping, SCF iterations) and the data structures it operates on; everything else hangs off those.
- Use tools: a language server (fortls) for "go to definition" and "find references", FORD's call graphs, `grep -rn` for the rest.
- **Read the tests and the input files** of example runs: they show how the code is meant to be used.
- Make small changes, one at a time, each verified by tests (Module 21's workflow).

Codes worth studying for their Fortran: the reference LAPACK (clear, heavily documented F77/F90), Quantum ESPRESSO (modern Fortran with MPI and GPUs), the Community Earth System Model and WRF (very large, modular), DFTB+ and CP2K (object-oriented modern Fortran), and the fortran-lang stdlib (contemporary style and testing).

:::quiz multi
Which practices make a computational result reproducible?
- [x] Recording the compiler version and options, e.g. with `compiler_version()` and `compiler_options()`
- [x] Recording the git commit of the code and the full input, including random seeds
- [ ] Rerunning until the result looks right, then keeping that run
- [x] Writing results with enough digits (or in binary) to allow exact comparison
- [ ] Using `-ffast-math` so that results are identical on every machine
> Selecting the run that "looks right" is the opposite of reproducibility. `-ffast-math` allows the compiler to reorder floating-point operations, which makes results *less* reproducible across compilers and machines.
:::

## Where to go next

- **The standard itself**: *Modern Fortran Explained* (Metcalf, Reid, Cohen) is the authoritative book; the Fortran 2023 standard and the J3/WG5 documents describe what's coming (templates, generics).
- **Numerical methods**: *Numerical Recipes* (with care: some algorithms are dated), Higham's *Accuracy and Stability of Numerical Algorithms*, Trefethen and Bau's *Numerical Linear Algebra*, LeVeque's books on finite differences and finite volumes.
- **Parallel programming**: Hager and Wellein, *Introduction to High Performance Computing for Scientists and Engineers*; the OpenMP and MPI standards; vendor GPU guides.
- **Practice**: contribute to stdlib or an open-source scientific code; port one of this course's projects to a GPU; join the fortran-lang Discourse.

## Challenge questions

**1.** Your code gives slightly different results with gfortran and ifx. How do you decide whether this is acceptable?

:::answer Answer
Quantify and explain the difference. Different compilers order floating-point operations differently, use fused multiply-adds, and implement elementary functions differently, so differences at the level of the algorithm's rounding error (estimated with Module 14's tools: condition numbers, convergence tolerances) are expected and acceptable. Check that the difference doesn't exceed that level, doesn't grow systematically with run length (beyond what chaos explains), and that both builds pass the test suite with strict checks (`-fcheck=all`, `-check all`); larger differences usually reveal real bugs, such as uninitialised variables, out-of-bounds accesses or non-standard code that each compiler interprets differently.
:::

**2.** Why should a long-lived scientific code depend on as few compiler-specific features as possible?

:::answer Answer
Supercomputers, compilers and vendors change over a code's lifetime (often 20+ years); a code tied to one compiler's extensions (Cray pointers, `real*8`, vendor directives, non-standard intrinsics) can become unbuildable or lose performance when the platform changes, as happened to many codes when moving to GPUs. Standard Fortran (checked with `-std=f2018`), with platform-specific parts isolated in a few modules, keeps the code portable, lets you use the best compiler for each machine, and allows several compilers to check it.
:::

## Module project: a production-style simulation program

**Goal.** Package a 2-D heat-diffusion simulation as a small, well-behaved program, the way a research code should be:

- options from "command-line" arguments (simulated here with an array of strings, since the browser runner passes none) overriding defaults from a **namelist** input;
- a log with timestamps and the full **provenance** (compiler, options, parameters);
- **timing** of the main phases;
- a **checkpoint** written in binary at the end and a **CSV** output of a temperature profile;
- **validation**: the decay rate of the fundamental mode compared with the exact solution.

:::answer Full solution with line-by-line explanation
```fortran
module logging
    use, intrinsic :: iso_fortran_env, only: output_unit, int64, dp => real64
    implicit none
    private
    public :: log_msg, elapsed
    integer(int64), save :: t_start = -1
contains
    real(dp) function elapsed()
        integer(int64) :: t, rate
        call system_clock(t, rate)
        if (t_start < 0) t_start = t
        elapsed = real(t - t_start, dp) / real(rate, dp)
    end function elapsed

    subroutine log_msg(msg)
        character(len=*), intent(in) :: msg
        write (output_unit, '(a, f9.3, a, a)') '[', elapsed(), ' s] ', msg
    end subroutine log_msg
end module logging

module heat2d
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, params_t, step_ftcs
    type :: params_t
        integer :: n = 63                          ! interior points per side
        real(dp) :: kappa = 1.0_dp
        real(dp) :: t_end = 0.02_dp
        real(dp) :: courant = 0.2_dp               ! kappa dt / h^2 (stable below 0.25)
        character(len=64) :: output = 'profile.csv'
    end type params_t
contains
    pure subroutine step_ftcs(u, r)                ! one explicit step on the interior of u(0:n+1, 0:n+1)
        real(dp), intent(inout) :: u(0:, 0:)
        real(dp), intent(in) :: r
        integer :: n
        n = size(u, 1) - 2
        u(1:n, 1:n) = u(1:n, 1:n) + r * (u(0:n - 1, 1:n) + u(2:n + 1, 1:n) + u(1:n, 0:n - 1) &
                                         + u(1:n, 2:n + 1) - 4.0_dp * u(1:n, 1:n))
    end subroutine step_ftcs
end module heat2d

program heat_app
    use, intrinsic :: iso_fortran_env, only: compiler_version, compiler_options
    use heat2d
    use logging
    implicit none
    type(params_t) :: p
    real(dp), allocatable :: u(:, :)
    real(dp) :: h, dt, t, amp0, amp, rate_exact, rate_measured, t_loop
    integer :: n, nml_n, i, j, n_steps, step, u_out, ios
    real(dp) :: nml_kappa, nml_t_end, nml_courant
    character(len=64) :: nml_output
    character(len=20) :: args(2)
    character(len=200) :: msg
    namelist /heat/ nml_n, nml_kappa, nml_t_end, nml_courant, nml_output

    call log_msg('heat_app starting')
    call log_msg('compiler: ' // compiler_version())
    call log_msg('options:  ' // compiler_options())

    ! --- 1. defaults, then a namelist input (here from a scratch file standing in for an input deck)
    nml_n = p%n
    nml_kappa = p%kappa
    nml_t_end = p%t_end
    nml_courant = p%courant
    nml_output = p%output
    open (newunit=u_out, status='scratch', action='readwrite')
    write (u_out, '(a)') '&heat nml_n = 63, nml_t_end = 0.03 /'
    rewind (u_out)
    read (u_out, nml=heat, iostat=ios, iomsg=msg)
    close (u_out)
    if (ios /= 0) error stop 'bad input: ' // trim(msg)
    p = params_t(nml_n, nml_kappa, nml_t_end, nml_courant, nml_output)

    ! --- 2. command-line style overrides (a real program would use get_command_argument)
    args = [character(len=20) :: '--courant=0.24', '--t_end=0.05']
    do i = 1, size(args)
        call apply_option(args(i))
    end do

    ! --- 3. echo every parameter for the record
    write (msg, '(a, i0, a, f6.3, a, f8.5, a, f5.3)') 'parameters: n = ', p%n, ', kappa = ', p%kappa, &
                                                     ', t_end = ', p%t_end, ', courant = ', p%courant
    call log_msg(trim(msg))

    ! --- 4. set up and run
    n = p%n
    h = 1.0_dp / (n + 1)
    dt = p%courant * h**2 / p%kappa
    n_steps = nint(p%t_end / dt)
    allocate (u(0:n + 1, 0:n + 1))
    u = 0.0_dp
    do j = 1, n
        do i = 1, n
            u(i, j) = sin(acos(-1.0_dp) * i * h) * sin(acos(-1.0_dp) * j * h)   ! the fundamental mode
        end do
    end do
    amp0 = u((n + 1) / 2, (n + 1) / 2)
    write (msg, '(a, i0, a, es10.3)') 'running ', n_steps, ' steps with dt = ', dt
    call log_msg(trim(msg))
    t_loop = elapsed()
    do step = 1, n_steps
        call step_ftcs(u, p%courant)
    end do
    t_loop = elapsed() - t_loop
    t = n_steps * dt
    write (msg, '(a, f8.4, a, f7.1, a)') 'time loop: ', t_loop, ' s (', &
          real(n, dp)**2 * n_steps / max(t_loop, 1.0e-9_dp) / 1.0e6_dp, ' Mupdates/s)'
    call log_msg(trim(msg))

    ! --- 5. validation: the fundamental mode decays like exp(-2 pi^2 kappa t)
    amp = u((n + 1) / 2, (n + 1) / 2)
    rate_measured = -log(amp / amp0) / t
    rate_exact = 2.0_dp * acos(-1.0_dp)**2 * p%kappa
    write (msg, '(a, f10.5, a, f10.5, a, es9.2)') 'decay rate: ', rate_measured, '  exact: ', rate_exact, &
          '  rel. error: ', abs(rate_measured / rate_exact - 1.0_dp)
    call log_msg(trim(msg))

    ! --- 6. outputs: a CSV profile and a binary checkpoint
    open (newunit=u_out, file=trim(p%output), status='replace', action='write')
    write (u_out, '(a)') 'x,u'
    do i = 0, n + 1
        write (u_out, '(f8.5, ",", es14.6)') i * h, u(i, (n + 1) / 2)
    end do
    close (u_out)
    open (newunit=u_out, file='heat.chk', access='stream', form='unformatted', status='replace')
    write (u_out) n, t, u
    close (u_out)
    call log_msg('wrote ' // trim(p%output) // ' and heat.chk')
    open (newunit=u_out, file=trim(p%output))           ! tidy up (a real run would keep them)
    close (u_out, status='delete')
    open (newunit=u_out, file='heat.chk')
    close (u_out, status='delete')
    call log_msg('done')
contains
    subroutine apply_option(arg)
        character(len=*), intent(in) :: arg
        integer :: eq, ios2
        character(len=:), allocatable :: key, value
        eq = index(arg, '=')
        if (arg(1:2) /= '--' .or. eq <= 3) then
            call log_msg('ignoring malformed option: ' // trim(arg))
            return
        end if
        key = arg(3:eq - 1)
        value = trim(arg(eq + 1:))
        select case (key)
        case ('courant')
            read (value, *, iostat=ios2) p%courant
        case ('t_end')
            read (value, *, iostat=ios2) p%t_end
        case ('n')
            read (value, *, iostat=ios2) p%n
        case default
            ios2 = 1
        end select
        if (ios2 /= 0) then
            call log_msg('could not use option ' // trim(arg))
        else
            call log_msg('option ' // trim(arg))
        end if
        if (p%courant >= 0.25_dp) error stop 'courant number must be below 0.25 for stability'
    end subroutine apply_option
end program heat_app
```

**Layers.** Defaults live in the derived type `params_t` (default initialisation), the namelist overrides some of them, and "command-line" options override the namelist: the usual precedence in research codes. The namelist reads into separate variables because a namelist group can't contain components; they're copied into the type with the structure constructor.

**Logging and provenance.** Every message carries the elapsed wall time (the module remembers the start time on the first call); the log records the compiler version and options, every option applied, and the final parameters, so anyone can tell exactly how a result was produced. The compiler options string is long with this course's flags: in a production log it's exactly what you want.

**Defensive input.** Malformed or unknown options are reported and ignored rather than crashing; a physically invalid value (a Courant number at or above the explicit stability limit, 0.25 in 2-D) stops the program with a clear message before any time is wasted.

**Validation built in.** The initial condition is the fundamental mode sin(πx) sin(πy), which decays exactly like e^(−2π²κt). The program measures the decay rate at the centre and compares: the relative error is a fraction of a per cent (the discrete Laplacian's eigenvalue differs from −2π² by O(h²)), a check that every run performs for free.

**Outputs.** A small CSV profile for quick plotting and a binary stream checkpoint with a header (n, t) for restarting (Module 13); the program deletes them at the end only because the browser runner has no use for them.

**Extensions.** Read the real command line with `get_command_argument`; write the checkpoint and profile to HDF5; restart from the checkpoint; add OpenMP to `step_ftcs` (Module 23) and report the thread count in the log; turn the program into an fpm project with `src/`, `app/` and `test/` directories and a CI workflow (Module 19).
:::
