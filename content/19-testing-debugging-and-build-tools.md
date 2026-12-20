---
title: Testing, Debugging and Build Tools
part: Part IV · Software Engineering
focus: ★★★ Core
time: 8 h
summary: Why scientific code needs tests and what to test (known solutions, invariants, convergence rates, regression values); unit-testing frameworks (test-drive, pFUnit, veggies) and the structure of a test; assertions and design by contract with error stop; the compiler as your first debugger (-Wall -Wextra -fcheck=all -ffpe-trap -finit-real=snan); backtraces, gdb, Valgrind and AddressSanitizer; a debugging method; building multi-file programs: compilation order and module dependencies, Makefiles, the Fortran Package Manager (fpm) and CMake; continuous integration. Project: a small unit-testing framework in pure Fortran, with test registration, fixtures, approximate comparisons and a summary report, used to test a statistics module.
---

A simulation that runs and prints numbers isn't necessarily right. Scientific code is notoriously hard to check, because the correct answer is usually unknown; that's why we compute it. Good practice compensates with tests that check what *can* be known, compilers set to catch mistakes, and builds that are reproducible. This module covers those habits and the tools of the modern Fortran ecosystem.

## 19.1 What to test in scientific code

You rarely know the exact answer to the problem you care about, but you can almost always test:

- **Known solutions**: special cases with analytic answers (a harmonic oscillator, a 1-D Poisson problem with a quadratic solution, a matrix with known eigenvalues).
- **Invariants and conservation laws**: energy, momentum, mass, symmetry of a matrix, normalisation of a probability.
- **Convergence rates**: halving the step must reduce the error by 2ᵖ for an order-p method (Module 16). A method that converges at the wrong rate has a bug, even if its answers look plausible.
- **Consistency**: two different methods, or a fast and a slow implementation, agree; a parallel run matches a serial one.
- **Edge cases**: empty arrays, a single element, zero, negative values, values near overflow.
- **Regression values**: results from a trusted earlier version, to detect unintended changes.

**Unit tests** check one procedure in isolation; **integration tests** check that components work together; **regression tests** compare whole runs with stored results. Every bug you fix should get a test that would have caught it.

## 19.2 Unit-testing frameworks

Every exercise in this course is graded by a tiny framework, `check_mod`, with `check`, `check_eq`, `check_close` and `check_done`. Real projects use one of:

- **test-drive**: a lightweight framework used by the Fortran standard library; tests are procedures collected into suites, run by `fpm test`.
- **pFUnit**: a full-featured framework (used by NASA and climate models) with a preprocessor for `@test` annotations, parameterised tests and MPI support.
- **veggies/garden**: specification-style tests ("describe … it …").

A test-drive test looks like this:

```fortran norun
module test_stats
    use testdrive, only: new_unittest, unittest_type, error_type, check
    use stats, only: mean
    implicit none
contains
    subroutine collect_stats(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)
        testsuite = [new_unittest("mean of a constant", test_mean_constant), &
                     new_unittest("mean of an empty array", test_mean_empty, should_fail=.true.)]
    end subroutine collect_stats

    subroutine test_mean_constant(error)
        type(error_type), allocatable, intent(out) :: error
        call check(error, mean([2.0, 2.0, 2.0]), 2.0)
    end subroutine test_mean_constant

    subroutine test_mean_empty(error)
        type(error_type), allocatable, intent(out) :: error
        call check(error, mean([real ::]), 0.0)
    end subroutine test_mean_empty
end module test_stats
```

The pattern is the same in every framework: small, independent test procedures, each checking one behaviour with a descriptive name, collected and run by a driver that reports failures and sets a non-zero exit status (so build systems and CI notice). The module project builds such a framework from scratch.

## 19.3 Assertions and contracts

A test checks code from the outside; an **assertion** checks it from the inside, stopping the program the moment an assumption is violated:

```fortran exit
module checked_math
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function safe_log(x)
        real(dp), intent(in) :: x
        if (.not. x > 0.0_dp) error stop 'safe_log: argument must be positive'   ! precondition
        safe_log = log(x)
    end function safe_log

    function normalise(p) result(q)
        real(dp), intent(in) :: p(:)
        real(dp) :: q(size(p))
        if (any(p < 0.0_dp)) error stop 'normalise: negative probability'        ! precondition
        q = p / sum(p)
        if (abs(sum(q) - 1.0_dp) > 1.0e-12_dp) error stop 'normalise: postcondition failed'
    end function normalise
end module checked_math

program contracts
    use checked_math
    implicit none
    print '(4f8.4)', normalise([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp])
    print '(f8.4)', safe_log(2.0_dp)
    print '(f8.4)', safe_log(-1.0_dp)        ! stops here with the precondition message
end program contracts
```

Since Fortran 2008, `error stop` is allowed in **pure** procedures, so even `pure` and `elemental` code can check its arguments. Checking **preconditions** (what the caller must guarantee), **postconditions** (what the procedure guarantees) and **invariants** (what a type always satisfies) is called *design by contract*. Expensive checks can be guarded by a module-level logical constant (`logical, parameter :: debug = .true.`), which the compiler removes entirely when it's `.false.`.

## 19.4 The compiler as debugger

The cheapest bugs to fix are the ones the compiler finds. Use two sets of flags: one for development, one for production.

| Flag (gfortran) | Catches |
|---|---|
| `-std=f2018` | non-standard extensions that won't port |
| `-Wall -Wextra` | unused and uninitialised variables, conversions, suspicious comparisons, … |
| `-Wimplicit-interface` | calls to procedures without explicit interfaces |
| `-fcheck=all` | array bounds, unallocated arrays, pointer errors, recursion, string lengths, at run time |
| `-ffpe-trap=invalid,zero,overflow` | the first NaN-producing, division-by-zero or overflowing operation |
| `-finit-real=snan -finit-integer=-99999999` | use of uninitialised variables (they start as signalling NaN or a weird value) |
| `-g -fbacktrace` | line numbers and a call stack in error messages |
| `-O0` | no optimisation: the debugger sees every variable |

With Intel's `ifx` the equivalents are `-warn all -check all -fpe0 -traceback -g`. Every runnable example in this course is compiled with `-std=f2018 -Wall -Wextra -fcheck=all -g`. Here is what `-fcheck=all` reports for an off-by-one error:

```fortran error
program off_by_one
    implicit none
    real :: x(10)
    integer :: i
    x = 1.0
    do i = 1, 10
        x(i) = x(i) + x(i + 1)          ! reads x(11) when i = 10
    end do
    print *, sum(x)
end program off_by_one
```

The message names the file, line, array, index and bounds. Without `-fcheck=bounds` the program silently reads whatever lies after `x` in memory and prints a plausible-looking wrong answer, the worst kind of bug. Production builds drop the checks for speed (`-O2` or `-O3`, often `-march=native`), but **run your test suite with the checks on**.

:::quiz multi
Which compile-time or run-time options would catch these bugs?
- [x] `-fcheck=bounds`: writing to `a(n+1)` in an array of size n
- [x] `-Wall`: a variable that is used before it's given a value (often, not always)
- [x] `-ffpe-trap=invalid`: a computation that produces NaN deep inside a long loop
- [ ] `-O3`: an argument passed in the wrong order
- [x] An explicit interface (a module): calling a procedure with the wrong number of arguments
> Optimisation finds no bugs (it can make undefined behaviour stranger). Arguments in the wrong order but of matching types can only be caught by keyword arguments or tests.
:::

## 19.5 Debuggers and memory checkers

- **Backtraces**: with `-g -fbacktrace`, a crash prints the chain of procedure calls with line numbers. Read it from the top frame of *your* code.
- **gdb** (or `lldb`, or a graphical front end in VS Code): run `gdb ./prog`, then `break solver.f90:42`, `run`, `print x(3:5)`, `next`, `step`, `backtrace`, `watch residual`. Fortran arrays and derived types can be printed; `print *a@10` shows ten elements behind a pointer. For crashes in parallel programs, run under gdb per process or use a parallel debugger (DDT, TotalView).
- **Valgrind** (`valgrind ./prog`) detects reads of uninitialised memory, invalid accesses outside heap blocks and memory leaks (pointer memory never deallocated, Module 11), at a 20–50× slowdown.
- **AddressSanitizer** (`-fsanitize=address -g`, supported by gfortran) finds the same kinds of errors much faster, plus stack-buffer overflows; `-fsanitize=undefined` catches some undefined behaviour (such as integer overflow).

**A debugging method** that works:

1. **Reproduce** the bug reliably, with the smallest input you can.
2. **Recompile with all checks** (the table above). Many bugs end here.
3. **Bisect**: find the first place where values become wrong (print or assert intermediate results, or `git bisect` to find the commit that introduced it).
4. **Form a hypothesis**, change one thing, test it. Don't change several things at once.
5. **Fix, then add a test** that fails without the fix.

:::exercise Find and fix the bugs
The `moving_average` function below should return the centred average of each element and its neighbours within distance `w` (fewer neighbours near the ends, so every average uses only existing elements). For example, with w = 1 the first result is (x₁ + x₂)/2 and the second (x₁ + x₂ + x₃)/3. The starter has **three** bugs. Run the tests, read the failures (and the run-time error), and fix them.

```fortran starter
module smoothing
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function moving_average(x, w) result(y)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: w
        real(dp) :: y(size(x))
        integer :: i, lo, hi
        do i = 1, size(x)
            lo = max(0, i - w)
            hi = min(size(x) + 1, i + w)
            y(i) = sum(x(lo:hi)) / (hi - lo)
        end do
    end function moving_average
end module smoothing
```

```fortran solution
module smoothing
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function moving_average(x, w) result(y)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: w
        real(dp) :: y(size(x))
        integer :: i, lo, hi
        do i = 1, size(x)
            lo = max(1, i - w)                       ! bug 1: arrays start at 1
            hi = min(size(x), i + w)                 ! bug 2: the last element is size(x)
            y(i) = sum(x(lo:hi)) / (hi - lo + 1)     ! bug 3: lo:hi holds hi - lo + 1 elements
        end do
    end function moving_average
end module smoothing
```

```fortran tests
program test_smoothing
    use smoothing
    use check_mod
    implicit none
    real(dp) :: x(5), y(5)
    integer :: i
    x = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]
    y = moving_average(x, 1)
    call check_close('w = 1, interior', y(2:4), [2.0_dp, 3.0_dp, 4.0_dp], 1.0e-14_dp)
    call check_close('w = 1, ends', [y(1), y(5)], [1.5_dp, 4.5_dp], 1.0e-14_dp)
    call check_close('w = 0 is the identity', moving_average(x, 0), x, 0.0_dp)
    call check_close('constant data stay constant', moving_average([(7.0_dp, i = 1, 9)], 3), &
                     [(7.0_dp, i = 1, 9)], 1.0e-14_dp)
    call check_close('w larger than the array', moving_average(x, 10), [(3.0_dp, i = 1, 5)], 1.0e-14_dp)
    call check_done()
end program test_smoothing
```

**Line by line.** Bug 1, `max(0, …)`, reads `x(0)`, which `-fcheck=bounds` reports immediately as a run-time error with the line number. Bug 2, `min(size(x) + 1, …)`, reads one past the end, also caught by bounds checking, but only once bug 1 is fixed: fix the first error first, because later ones may be consequences. Bug 3 is silent: the section `x(lo:hi)` contains hi − lo + 1 elements, and dividing by hi − lo gives averages that are slightly too large. Only a test with a known answer catches that kind of bug, which is why the tests include constant data (the average of a constant must be the constant) and the identity case w = 0 (which, with bug 3, divides by zero).
:::

:::exercise Property checks for a sort routine
When the exact output is tedious to write down, test **properties** that every correct output must have. For a sorting routine: the output is in non-decreasing order, and it is a permutation of the input (same values, same multiplicities). In a module `properties`, write:

- `logical function is_sorted(x)` for a real array (empty and single-element arrays are sorted);
- `logical function is_permutation_of(a, b)`: true if the integer arrays a and b contain the same values with the same counts. Sort copies of both with any simple method and compare, or count occurrences.

The tests use them to check a sort routine on random data.

```fortran starter
module properties
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure logical function is_sorted(x)
        real(dp), intent(in) :: x(:)
        is_sorted = size(x) >= 0
    end function is_sorted

    pure logical function is_permutation_of(a, b)
        integer, intent(in) :: a(:), b(:)
        is_permutation_of = size(a) == size(b)
    end function is_permutation_of
end module properties
```

```fortran solution
module properties
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure logical function is_sorted(x)
        real(dp), intent(in) :: x(:)
        integer :: n
        n = size(x)
        is_sorted = .true.
        if (n > 1) is_sorted = all(x(2:n) >= x(1:n - 1))
    end function is_sorted

    pure logical function is_permutation_of(a, b)
        integer, intent(in) :: a(:), b(:)
        integer :: i
        is_permutation_of = size(a) == size(b)
        if (.not. is_permutation_of) return
        do i = 1, size(a)                            ! every value occurs equally often in both
            if (count(a == a(i)) /= count(b == a(i))) then
                is_permutation_of = .false.
                return
            end if
        end do
    end function is_permutation_of
end module properties
```

```fortran tests
program test_properties
    use properties
    use check_mod
    implicit none
    real(dp) :: r(200)
    integer :: k(200), sorted_k(200), i, j, t
    call check('empty array is sorted', is_sorted([real(dp) ::]))
    call check('sorted example', is_sorted([1.0_dp, 2.0_dp, 2.0_dp, 5.0_dp]))
    call check('unsorted example', .not. is_sorted([1.0_dp, 3.0_dp, 2.0_dp]))
    call check('permutation', is_permutation_of([3, 1, 2, 1], [1, 1, 2, 3]))
    call check('different multiplicities', .not. is_permutation_of([1, 1, 2], [1, 2, 2]))
    call check('different sizes', .not. is_permutation_of([1, 2], [1, 2, 2]))
    call random_number(r)
    k = int(r * 20)                                  ! many repeated values
    sorted_k = k
    do i = 2, size(sorted_k)                         ! the routine under test: insertion sort
        t = sorted_k(i)
        j = i - 1
        do while (j >= 1)
            if (sorted_k(j) <= t) exit
            sorted_k(j + 1) = sorted_k(j)
            j = j - 1
        end do
        sorted_k(j + 1) = t
    end do
    call check('sort output is sorted', is_sorted(real(sorted_k, dp)))
    call check('sort output is a permutation of the input', is_permutation_of(sorted_k, k))
    call check_done()
end program test_properties
```

**Line by line.** `is_sorted` compares each element with its predecessor in one whole-array expression; the `if (n > 1)` guard handles empty and single-element arrays (for them the sections would be empty and `all` of an empty array is `.true.` anyway, but the guard states the intent). `is_permutation_of` checks that every value of `a` occurs as often in `b` as in `a`; with equal sizes, that's enough. It's O(n²), fine for test data. Together the two properties pin down a sort completely: a sorted permutation of the input *is* the sorted input. **Property-based testing** generalises this idea, running such checks on many random inputs, which is how the test exercises the sort here.
:::

## 19.6 Building multi-file programs

Real programs live in many files, and Fortran modules impose an **order**: a module must be compiled (producing its `.mod` file) before any file that `use`s it.

```text
gfortran -c constants.f90           # -> constants.o, constants.mod
gfortran -c physics.f90             # uses constants: needs constants.mod
gfortran -c main.f90                # uses physics
gfortran constants.o physics.o main.o -o sim   # link
```

:::quiz single
`main.f90` uses module `solver`, which is in `solver.f90` and uses module `grid` in `grid.f90`. In which order must they be compiled?
- [ ] `main.f90`, then `solver.f90`, then `grid.f90`
- [x] `grid.f90`, then `solver.f90`, then `main.f90`
- [ ] Any order, as long as they're linked together at the end
- [ ] `solver.f90` first, because it's in the middle of the dependency chain
> Compiling a file that `use`s a module needs that module's `.mod` file, which only exists after the module's own file has been compiled. So the order follows the dependency chain from the bottom: grid, solver, main. Linking order doesn't matter for this.
:::

### Make

A Makefile records the dependencies so that only what changed is recompiled:

```make
FC = gfortran
FFLAGS = -std=f2018 -Wall -Wextra -O2
OBJS = constants.o physics.o main.o

sim: $(OBJS)
	$(FC) $(FFLAGS) $^ -o $@

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

physics.o: constants.o          # module dependencies must be listed by hand
main.o: physics.o constants.o

clean:
	rm -f *.o *.mod sim
```

The hand-written module dependencies are the weak point: forget one and the build uses a stale `.mod`. Tools such as `makedepf90` or `fortdepend` generate them.

### fpm: the Fortran Package Manager

**fpm** (`fpm new`, `fpm build`, `fpm run`, `fpm test`) works out the module dependencies itself, fetches dependencies from git, and follows a conventional layout, much like Rust's cargo:

```text
my_project/
├── fpm.toml            # name, version, dependencies, compiler settings
├── src/                # library modules
├── app/                # main programs
└── test/               # test programs, run by "fpm test"
```

```toml
name = "my_project"
version = "0.1.0"

[build]
auto-executables = true
auto-tests = true

[dependencies]
stdlib = "*"                                      # the Fortran standard library

[dev-dependencies]
test-drive.git = "https://github.com/fortran-lang/test-drive"
```

For new projects, fpm is the easiest start. The Fortran-lang community (fortran-lang.org) also maintains **stdlib**, a growing standard library (sorting, statistics, linear algebra, strings, hash maps), and a package index.

### CMake

Large and mixed-language projects (Fortran with C, C++, CUDA, MPI, HDF5) mostly use **CMake**, which understands Fortran module dependencies natively:

```cmake
cmake_minimum_required(VERSION 3.20)
project(sim LANGUAGES Fortran)
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules)
add_library(physics src/constants.f90 src/physics.f90)
add_executable(sim app/main.f90)
target_link_libraries(sim PRIVATE physics)
find_package(OpenMP REQUIRED)
target_link_libraries(physics PUBLIC OpenMP::OpenMP_Fortran)
enable_testing()
add_test(NAME physics_tests COMMAND test_physics)
```

## 19.7 Continuous integration

**Continuous integration** (CI) runs the build and the test suite automatically on every push, on several compilers and platforms. With GitHub Actions, a workflow file `.github/workflows/ci.yml` like this tests a project with gfortran on every commit:

```yaml
name: CI
on: [push, pull_request]
jobs:
  test:
    runs-on: ubuntu-latest
    strategy:
      matrix:
        gcc: [12, 13, 14]
    steps:
      - uses: actions/checkout@v4
      - uses: fortran-lang/setup-fortran@v1
        with: { compiler: gcc, version: "${{ matrix.gcc }}" }
      - uses: fortran-lang/setup-fpm@v7
      - run: fpm test --flag "-fcheck=all -Wall"
```

Testing on several compilers (gfortran, ifx, flang) catches non-portable code early; each compiler finds different problems.

## Challenge questions

**1.** A simulation gives slightly different answers with `-O0` and `-O3`. Is that a bug?

:::answer Answer
Not necessarily. Optimisation may reorder floating-point operations (vectorised reductions, fused multiply-add instructions), which changes rounding; differences at the level of the method's rounding error are expected (Module 14). Large differences, or differences that grow with run time beyond what chaos explains, usually point to real bugs: uninitialised variables (whose garbage values change with the optimisation level), out-of-bounds accesses, or code that depends on undefined behaviour. Run with `-O0 -fcheck=all -finit-real=snan -ffpe-trap=invalid` to expose them, and compare results within a tolerance justified by error analysis, not bit for bit.
:::

**2.** Why is "the result looks reasonable" a poor test for scientific code?

:::answer Answer
Many bugs produce results that are plausible but wrong: an off-by-one error in a stencil changes the order of convergence but still gives smooth fields; a factor of 2 in a force rescales time; a missing term may only matter in some regimes. Plausibility checks catch gross errors only. Quantitative tests are needed: comparison with analytic solutions, measured convergence rates, conservation laws to a stated tolerance, and agreement between independent methods. A test should specify what result is expected and how closely.
:::

**3.** After adding a new module, `make` reports "Cannot open module file 'grid.mod'" only sometimes, depending on the order of the files or on `make -j`. Why?

:::answer Answer
Some object file that uses module `grid` doesn't list `grid.o` as a prerequisite in the Makefile. In a serial build it may still work if the files happen to be compiled in the right order; with `make -j` (parallel build) the dependent file may be compiled before `grid.mod` exists. Fix the dependency list (or generate it automatically), or switch to a build system that analyses module dependencies itself: fpm or CMake.
:::

## Module project: a unit-testing framework

**Goal.** Build a small but complete unit-testing framework in one module, `minitest`, and use it to test a statistics module. Features:

- tests are subroutines with a common interface, **registered** with a name in a test suite (procedure pointers);
- assertions `assert_true`, `assert_equal` (integers) and `assert_close` (reals, with a relative and absolute tolerance), which record failures with a message instead of stopping;
- a **fixture**: a setup routine run before each test;
- a runner that executes every test, catches failures, prints a plain-text report with timings, and returns a non-zero exit status if any test failed.

:::answer Full solution with line-by-line explanation
```fortran exit
module minitest
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    implicit none
    private
    public :: dp, suite_t, test_context_t

    type :: test_context_t                              ! passed to every test; collects failures
        integer :: n_checks = 0, n_failed = 0
        character(len=:), allocatable :: first_failure
    contains
        procedure :: assert_true, assert_equal, assert_close
        procedure, private :: fail
    end type test_context_t

    abstract interface
        subroutine test_iface(ctx)
            import :: test_context_t
            class(test_context_t), intent(inout) :: ctx
        end subroutine test_iface
        subroutine setup_iface()
        end subroutine setup_iface
    end interface

    type :: test_entry_t
        character(len=:), allocatable :: name
        procedure(test_iface), pointer, nopass :: run => null()
    end type test_entry_t

    type :: suite_t
        character(len=:), allocatable :: name
        type(test_entry_t), allocatable :: tests(:)
        procedure(setup_iface), pointer, nopass :: setup => null()
    contains
        procedure :: add, run_all
    end type suite_t

contains

    subroutine fail(self, msg)
        class(test_context_t), intent(inout) :: self
        character(len=*), intent(in) :: msg
        self%n_failed = self%n_failed + 1
        if (.not. allocated(self%first_failure)) self%first_failure = msg
    end subroutine fail

    subroutine assert_true(self, cond, what)
        class(test_context_t), intent(inout) :: self
        logical, intent(in) :: cond
        character(len=*), intent(in) :: what
        self%n_checks = self%n_checks + 1
        if (.not. cond) call self%fail(what // ' is false')
    end subroutine assert_true

    subroutine assert_equal(self, got, expected, what)
        class(test_context_t), intent(inout) :: self
        integer, intent(in) :: got, expected
        character(len=*), intent(in) :: what
        character(len=80) :: buf
        self%n_checks = self%n_checks + 1
        if (got /= expected) then
            write (buf, '(a, i0, a, i0)') ': got ', got, ', expected ', expected
            call self%fail(what // trim(buf))
        end if
    end subroutine assert_equal

    subroutine assert_close(self, got, expected, what, rtol, atol)
        class(test_context_t), intent(inout) :: self
        real(dp), intent(in) :: got, expected
        character(len=*), intent(in) :: what
        real(dp), intent(in), optional :: rtol, atol
        real(dp) :: r, a
        character(len=120) :: buf
        r = 1.0e-12_dp
        a = 0.0_dp
        if (present(rtol)) r = rtol
        if (present(atol)) a = atol
        self%n_checks = self%n_checks + 1
        if (ieee_is_nan(got) .or. .not. abs(got - expected) <= max(r * max(abs(got), abs(expected)), a)) then
            write (buf, '(a, es23.15, a, es23.15)') ': got ', got, ', expected ', expected
            call self%fail(what // trim(buf))
        end if
    end subroutine assert_close

    subroutine add(self, name, test)
        class(suite_t), intent(inout) :: self
        character(len=*), intent(in) :: name
        procedure(test_iface) :: test
        type(test_entry_t) :: entry
        entry%name = name
        entry%run => test
        if (.not. allocated(self%tests)) allocate (self%tests(0))
        self%tests = [self%tests, entry]
    end subroutine add

    integer function run_all(self) result(n_failed_tests)
        class(suite_t), intent(inout) :: self
        type(test_context_t) :: ctx
        integer :: i, n_checks
        integer(int64) :: t0, t1, rate
        character(len=40) :: label                          ! fixed length: left-justified in a40
        n_failed_tests = 0
        n_checks = 0
        print '(3a, i0, a)', 'suite ', self%name, ': ', size(self%tests), ' tests'
        do i = 1, size(self%tests)
            ctx = test_context_t()                              ! a fresh context for every test
            if (associated(self%setup)) call self%setup()        ! fixture
            call system_clock(t0, rate)
            call self%tests(i)%run(ctx)
            call system_clock(t1)
            n_checks = n_checks + ctx%n_checks
            label = self%tests(i)%name
            if (ctx%n_failed == 0) then
                print '(a, a40, i4, a, f8.3, a)', '  PASS  ', label, ctx%n_checks, ' checks', &
                      1000.0_dp * real(t1 - t0, dp) / rate, ' ms'
            else
                n_failed_tests = n_failed_tests + 1
                print '(a, a40, i4, a, i0, a)', '  FAIL  ', label, ctx%n_failed, ' of ', &
                      ctx%n_checks, ' checks failed'
                print '(2a)', '        first failure: ', ctx%first_failure
            end if
        end do
        print '(a, i0, a, i0, a, i0, a)', 'summary: ', size(self%tests) - n_failed_tests, ' passed, ', &
              n_failed_tests, ' failed, ', n_checks, ' checks'
    end function run_all
end module minitest

module stats                                         ! the code under test
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure real(dp) function mean(x)
        real(dp), intent(in) :: x(:)
        mean = 0.0_dp
        if (size(x) > 0) mean = sum(x) / size(x)
    end function mean

    pure real(dp) function variance(x)
        real(dp), intent(in) :: x(:)
        variance = 0.0_dp
        if (size(x) > 1) variance = sum((x - mean(x))**2) / (size(x) - 1)
    end function variance

    pure real(dp) function median(x)
        real(dp), intent(in) :: x(:)
        real(dp) :: s(size(x)), t
        integer :: i, j, n
        n = size(x)
        s = x
        do i = 2, n                                  ! insertion sort
            t = s(i)
            j = i - 1
            do while (j >= 1)
                if (s(j) <= t) exit
                s(j + 1) = s(j)
                j = j - 1
            end do
            s(j + 1) = t
        end do
        if (mod(n, 2) == 1) then
            median = s((n + 1) / 2)
        else
            median = 0.5_dp * (s(n / 2) + s(n / 2 + 1))
        end if
    end function median
end module stats

module stats_tests
    use minitest
    use stats
    implicit none
    real(dp), allocatable :: sample(:)               ! shared fixture data
contains
    subroutine make_sample()                         ! the fixture: runs before every test
        sample = [2.0_dp, 4.0_dp, 4.0_dp, 4.0_dp, 5.0_dp, 5.0_dp, 7.0_dp, 9.0_dp]
    end subroutine make_sample

    subroutine test_mean(ctx)
        class(test_context_t), intent(inout) :: ctx
        call ctx%assert_close(mean(sample), 5.0_dp, 'mean of the sample')
        call ctx%assert_close(mean([3.5_dp]), 3.5_dp, 'mean of one value')
        call ctx%assert_close(mean([real(dp) ::]), 0.0_dp, 'mean of nothing')
    end subroutine test_mean

    subroutine test_variance(ctx)
        class(test_context_t), intent(inout) :: ctx
        call ctx%assert_close(variance(sample), 32.0_dp / 7.0_dp, 'sample variance')
        call ctx%assert_close(variance(sample + 1.0e9_dp), 32.0_dp / 7.0_dp, 'shift invariance', rtol=1.0e-6_dp)
        call ctx%assert_close(variance([1.0_dp]), 0.0_dp, 'variance of one value')
    end subroutine test_variance

    subroutine test_median(ctx)
        class(test_context_t), intent(inout) :: ctx
        call ctx%assert_close(median(sample), 4.5_dp, 'median, even count')
        call ctx%assert_close(median([3.0_dp, 1.0_dp, 2.0_dp]), 2.0_dp, 'median, odd count')
        call ctx%assert_true(median(sample) <= maxval(sample), 'median <= max')
    end subroutine test_median

    subroutine test_deliberate_failure(ctx)          ! shows what a failure report looks like
        class(test_context_t), intent(inout) :: ctx
        call ctx%assert_equal(size(sample), 8, 'sample size')
        call ctx%assert_close(mean(sample), 5.1_dp, 'mean (wrong expectation on purpose)')
    end subroutine test_deliberate_failure
end module stats_tests

program run_tests
    use minitest
    use stats_tests
    implicit none
    type(suite_t) :: suite
    integer :: n_failed
    suite%name = 'stats'
    suite%setup => make_sample
    call suite%add('mean', test_mean)
    call suite%add('variance', test_variance)
    call suite%add('median', test_median)
    call suite%add('deliberately failing test', test_deliberate_failure)
    n_failed = suite%run_all()
    if (n_failed > 0) error stop 1                   ! non-zero exit status for CI
end program run_tests
```

This program fails on purpose (one deliberately wrong expectation), so it ends with a non-zero exit status, just as a CI run with a failing test would.

**Design.** Three types do the work. `test_context_t` is handed to each test and records the number of checks and failures, keeping the first failure message. `test_entry_t` pairs a name with a **procedure pointer** to the test subroutine (with `nopass`, because the pointer is called directly, not as a type-bound procedure). `suite_t` holds the list of tests and an optional fixture (also a procedure pointer).

**Assertions don't stop.** Unlike `check_done` in the course harness, an assertion records the failure and returns, so the rest of the test, and all other tests, still run: one run reports every failure. A fresh context per test keeps failures from leaking between tests.

**Approximate comparison.** `assert_close` uses the combined relative/absolute tolerance of Module 14 and treats NaN as a failure. The messages print values with 16 significant digits, so the report shows exactly how far off a result was.

**Fixture.** `make_sample` restores the shared data before every test, so a test that modifies `sample` can't affect the next one: tests must be independent and order-insensitive.

**Registration.** `add` appends to an allocatable array with an array constructor (simple; fine for dozens of tests). The procedure argument `procedure(test_iface) :: test` accepts any subroutine with the right interface, which is checked at compile time.

**Exit status.** `error stop 1` makes the process fail, which is how build tools, `fpm test`, CTest and CI decide whether the tests passed.

**Extensions.** Add `assert_close` for arrays with a report of the worst element; catch tests that crash (impossible in pure Fortran: a crash ends the process, which is why real frameworks can run each test in a separate process); add command-line filtering of tests by name with `get_command_argument`; write the results in JUnit XML so CI services can display them.
:::
