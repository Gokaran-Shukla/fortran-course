# Cheat sheet

The essentials of the whole course on one page. Each section links back to its module.

## Compiling ([Module 1](modules/01-how-fortran-works.html), [Module 19](modules/19-testing-debugging-and-build-tools.html), [Module 22](modules/22-performance-engineering.html))

| Purpose | Command |
|---|---|
| development (use always while learning) | `gfortran -std=f2018 -Wall -Wextra -fcheck=all -g -fbacktrace prog.f90 -o prog` |
| catch NaN and overflow at the source | add `-ffpe-trap=invalid,zero,overflow` |
| catch uninitialised reals | add `-finit-real=snan` |
| optimised build | `gfortran -O2 -march=native prog.f90 -o prog` (`-O3` for aggressive loop optimisation) |
| OpenMP / coarrays / OpenACC | `-fopenmp` / `-fcoarray=single` or OpenCoarrays `caf` / `-fopenacc` |
| MPI | `mpifort prog.f90 -o prog && mpirun -n 4 ./prog` |
| legacy fixed form | `-std=legacy -ffixed-form` (files ending in `.f`) |
| vectorisation report | `-fopt-info-vec-optimized`, `-fopt-info-vec-missed` |
| multi-file | compile modules first: `gfortran -c mod.f90 && gfortran -c main.f90 && gfortran mod.o main.o` |
| package manager | `fpm new proj`, `fpm build`, `fpm run`, `fpm test` |

## Program skeleton ([Module 1](modules/01-how-fortran-works.html), [Module 8](modules/08-modules-and-program-organisation.html))

```fortran norun
module physics
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, energy
contains
    pure real(dp) function energy(m, v)
        real(dp), intent(in) :: m, v
        energy = 0.5_dp * m * v**2
    end function energy
end module physics

program main
    use physics, only: dp, energy
    implicit none
    print '(a, f8.3)', 'E = ', energy(2.0_dp, 3.0_dp)
end program main
```

## Types and kinds ([Module 2](modules/02-types-kinds-and-numbers.html), [Module 14](modules/14-floating-point-and-numerical-accuracy.html))

| Declaration | Notes |
|---|---|
| `integer :: i` | default 32-bit; `integer(int64)` for counts above 2.1 × 10⁹ |
| `real(dp) :: x` | `dp = real64`, ~16 digits; literals need `_dp`: `0.1_dp` |
| `real(real128)` | ~34 digits, software-emulated (slow), good for reference values |
| `complex(dp) :: z` | `cmplx(a, b, dp)`, `real(z)`, `aimag(z)`, `conjg(z)`, `abs(z)` |
| `logical :: ok` | `.true.`, `.false.`, `.and.`, `.or.`, `.not.`, `.eqv.`, `.neqv.` |
| `character(len=20) :: s` | fixed length, blank-padded; `character(len=:), allocatable` grows |
| `integer, parameter :: n = 100` | named constant |

Traps: `1/2` is 0 (integer division); `0.1` without `_dp` is single precision; `-2**2` is −4; integer overflow is undefined; compare reals with a tolerance, never `==`.

| Inquiry | Value for `real64` |
|---|---|
| `epsilon(1.0_dp)` | 2.2 × 10⁻¹⁶ |
| `huge(1.0_dp)`, `tiny(1.0_dp)` | 1.8 × 10³⁰⁸, 2.2 × 10⁻³⁰⁸ |
| `precision`, `range` | 15, 307 |
| `spacing(x)`, `nearest(x, s)` | gap to the next real, the next real |
| `ieee_is_nan(x)` | NaN test (`use, intrinsic :: ieee_arithmetic`) |

## Control flow ([Module 3](modules/03-control-flow.html))

```fortran norun
if (x > 0.0_dp) then ... else if (x < 0.0_dp) then ... else ... end if
select case (n)
case (1:9);   ...
case (10, 20); ...
case default;  ...
end select
do i = 1, n, 2 ... end do                 ! counted loop (step 2)
do while (err > tol) ... end do
outer: do ... if (done) exit outer; if (skip) cycle outer; ... end do outer
block; real(dp) :: tmp; ... end block      ! local scope
```

## Procedures ([Module 4](modules/04-procedures.html))

| Feature | Syntax |
|---|---|
| function | `real(dp) function f(x) result(y)` |
| subroutine | `subroutine s(a, b)` … `call s(a, b)` |
| intent | `intent(in)`, `intent(out)`, `intent(inout)`: on every dummy |
| optional | `real(dp), intent(in), optional :: tol` … `if (present(tol))` |
| keyword call | `call solve(a, b, tol=1.0e-8_dp)` |
| pure / elemental | no side effects / also applies element-wise to arrays |
| recursion | `recursive function fact(n) result(f)` |
| procedure argument | `procedure(func_iface) :: f` with an `abstract interface` |

Arguments are passed by reference; a local initialised in its declaration (`integer :: n = 0`) is implicitly **saved** between calls.

## Arrays ([Module 5](modules/05-arrays-whole-array-programming.html), [Module 6](modules/06-arrays-dynamic-and-performance.html))

| Operation | Syntax |
|---|---|
| declare | `real(dp) :: a(10), m(3, 4), v(0:n+1)`; `real(dp), allocatable :: x(:)` |
| allocate | `allocate (x(n), stat=ierr)`; `deallocate (x)`; automatic at end of scope |
| grow | `x = [x, new]`, or `call move_alloc(tmp, x)` |
| construct | `[1, 2, 3]`, `[(i**2, i = 1, n)]`, `reshape([...], [2, 3])` |
| section | `a(2:8:2)`, `m(:, j)` (a column: contiguous), `m(i, :)` (a row: stride) |
| inquiry | `size`, `shape`, `lbound`, `ubound`, `rank`, `allocated` |
| reduce | `sum`, `product`, `maxval`, `minval`, `maxloc`, `count`, `any`, `all` (with `dim=`, `mask=`) |
| linear algebra | `matmul`, `dot_product`, `transpose`, `norm2` |
| masks | `where (a > 0) b = sqrt(a) elsewhere b = 0 end where`; `merge(t, f, mask)`; `pack` |
| shift | `cshift` (periodic), `eoshift` |
| dummy arguments | assumed shape `x(:)`, `m(:, :)`; `contiguous` if needed |

Memory is **column-major**: `m(i, j)` and `m(i+1, j)` are adjacent, so the **first index belongs in the innermost loop**.

## Strings ([Module 7](modules/07-characters-and-strings.html))

`len`, `len_trim`, `trim`, `adjustl`, `index(s, sub)`, `scan`, `verify`, `repeat`, `achar`/`iachar`, `//` (concatenate), `s(i:j)` (substring). Numbers ↔ text: `write (buf, '(i0)') n`, `read (buf, *, iostat=ios) x`.

## Derived types and objects ([Module 9](modules/09-derived-types-and-operator-overloading.html), [Module 10](modules/10-object-oriented-fortran.html))

```fortran norun
type :: particle_t
    real(dp) :: x(3) = 0.0_dp, m = 1.0_dp
    real(dp), allocatable :: history(:)          ! deep-copied on assignment
contains
    procedure :: kinetic                         ! call p%kinetic()
    generic :: operator(+) => add                ! overloading
end type particle_t

type, abstract :: shape_t                        ! an interface
contains
    procedure(area_iface), deferred :: area
end type shape_t
type, extends(shape_t) :: circle_t               ! inheritance
    real(dp) :: r
contains
    procedure :: area => circle_area
end type circle_t
class(shape_t), allocatable :: s                 ! polymorphic: dispatch at run time
allocate (s, source=circle_t(r=2.0_dp))
select type (s)
type is (circle_t); print *, s%r
end select
```

## Pointers ([Module 11](modules/11-pointers-and-dynamic-data-structures.html))

`real(dp), pointer :: p(:) => null()`; target needs `target`; `p => a(2:6)` (alias), `p = 0` (writes through); `associated(p)`, `nullify(p)`. Prefer `allocatable` for owning memory; pointer memory is never freed automatically. Procedure pointers: `procedure(iface), pointer :: f => null()`.

## Input and output ([Module 13](modules/13-input-and-output.html))

| Task | Code |
|---|---|
| open a file | `open (newunit=u, file='out.txt', status='replace', action='write', iostat=ios, iomsg=msg)` |
| formatted write | `write (u, '(a, i5, 3es15.6)') 'step', n, x(1:3)` |
| read until end | `do; read (u, *, iostat=ios) x; if (ios /= 0) exit; ...; end do` |
| binary, C-compatible | `access='stream', form='unformatted'`; `write (u) n, a` |
| namelist | `namelist /run/ n, dt` … `read (u, nml=run)` / `write (*, nml=run)` |
| edit descriptors | `i0` `i5.3` `f10.4` `f0.3` `es15.6` `en12.3` `g0` `a` `l1` `z8` `5x` `t20` `/` `:` `*(…)` |

## Numerical recipes in this course

| Problem | Method (module) |
|---|---|
| accurate sums | Kahan or pairwise summation ([14](modules/14-floating-point-and-numerical-accuracy.html)) |
| linear system | LU with partial pivoting; Cholesky for SPD; Thomas for tridiagonal ([15](modules/15-numerical-linear-algebra.html)) |
| large sparse SPD system | conjugate gradient, multigrid ([15](modules/15-numerical-linear-algebra.html), [27](modules/27-capstone-pde-solvers.html)) |
| eigenvalues | Jacobi rotations; Sturm bisection for tridiagonal; LAPACK `dsyev` ([15](modules/15-numerical-linear-algebra.html), [28](modules/28-capstone-quantum-mechanics.html)) |
| integrals | Simpson, Romberg, Gauss–Legendre ([16](modules/16-differential-equations-and-integration.html)) |
| ODEs | RK4, adaptive Dormand–Prince; implicit for stiff; Verlet for Hamiltonian ([16](modules/16-differential-equations-and-integration.html)) |
| roots / minima | safeguarded Newton; golden section ([17](modules/17-roots-optimisation-interpolation-fft.html)) |
| spectra | FFT with a window ([17](modules/17-roots-optimisation-interpolation-fft.html)) |
| integrals in many dimensions, thermal averages | Monte Carlo, Metropolis ([18](modules/18-random-numbers-and-monte-carlo.html)) |

## Interoperability ([Module 20](modules/20-interoperability-with-c-and-python.html))

```fortran norun
use, intrinsic :: iso_c_binding
interface
    real(c_double) function c_expm1(x) bind(c, name='expm1')
        import :: c_double
        real(c_double), value :: x
    end function c_expm1
end interface
real(c_double) function trapz(n, x, y) bind(c, name='trapz')   ! callable from C and Python
```

C arrays `a[rows][cols]` are Fortran `a(cols, rows)`; strings need `// c_null_char`; callbacks need `bind(c)` and `c_funloc`.

## Parallel programming ([Modules 23–25](modules/23-openmp.html))

```fortran norun
!$omp parallel do default(none) shared(a, b, n) private(i) reduction(+:s) schedule(dynamic, 4)
do i = 1, n
    s = s + a(i) * b(i)
end do
!$omp end parallel do

real(dp) :: halo(0:n+1)[*]                       ! coarrays
halo(0)[me + 1] = halo(n); sync images(me + 1)
call co_sum(s)

call MPI_Allreduce(local, total, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD)   ! use mpi_f08

do concurrent (i = 1:n)                          ! may be offloaded to a GPU
    y(i) = a * x(i) + y(i)
end do
```

| Model | Memory | Unit of parallelism | Synchronise with |
|---|---|---|---|
| OpenMP | shared | threads | `reduction`, `atomic`, `critical`, barriers |
| Coarrays | distributed | images (1-based) | `sync all`, `sync images`, collectives |
| MPI | distributed | ranks (0-based) | messages, collectives |
| GPU (OpenACC / OpenMP target / `do concurrent`) | device memory | thousands of threads | data regions; keep data on the device |

## Performance rules ([Module 22](modules/22-performance-engineering.html))

1. Measure first (`system_clock`, a profiler); optimise only the hot spots.
2. First index innermost; contiguous data; structure of arrays for hot loops.
3. Improve the algorithm before the arithmetic (O(N²) → O(N log N) or O(N)).
4. Avoid hidden temporaries (`-Warray-temporaries`) and allocation inside loops.
5. Keep inner loops simple so they vectorise; use `-O2 -march=native`.
6. Know whether a kernel is memory- or compute-bound (roofline).
7. Never use `-ffast-math` globally on code that needs IEEE semantics.

## Legacy translation table ([Module 21](modules/21-legacy-fortran-and-modernisation.html))

| Old | New |
|---|---|
| `REAL*8`, `DOUBLE PRECISION` | `real(dp)` |
| implicit typing | `implicit none` |
| `COMMON /B/ X, Y` | module variables, arguments, derived types |
| `DO 10 I = 1, N … 10 CONTINUE` | `do i = 1, n … end do` |
| `GOTO`, arithmetic `IF`, computed `GOTO` | `if`, `select case`, `exit`, `cycle` |
| `DIMENSION A(*)`, `A(N)` dummies | `a(:)` assumed shape |
| work arrays `WORK(LWORK)` | allocatable locals |
| statement functions | internal or module procedures |
| `INCLUDE 'x.inc'` | `use` a module |
