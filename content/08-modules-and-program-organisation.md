---
title: Modules and Program Organisation
part: Part II · Modern Fortran
focus: ★★★ Core
time: 8 h
summary: Modules as the unit of organisation: what goes in the specification part and what after contains; use, use only and renaming; public and private, default-private modules, and the protected attribute; module variables and when global state is acceptable; generic interfaces that give one name to several procedures; interface blocks for external procedures and libraries; submodules that separate interface from implementation and stop recompilation cascades; dependency order and layered design. Project: a physical-constants and units library in several modules, used to compute atomic-physics quantities.
---

A program of a few hundred lines can live in one file with a couple of modules. A research code of a hundred thousand lines needs structure: which code may see which data, what each part promises to the rest, and how to change one part without breaking or recompiling everything else. Fortran's answer is the **module**, and, since Fortran 2008, the **submodule**. This module shows how to design with them.

## 8.1 Anatomy of a module

```fortran norun
module heat_transfer
    use, intrinsic :: iso_fortran_env, only: dp => real64    ! 1. use statements come first
    use material_properties, only: conductivity               !    (another module of the program)
    implicit none                                             ! 2. implicit none
    private                                                   ! 3. everything private by default...
    public :: conduction_flux, stefan_boltzmann, surface_t    !    ...except what is listed

    real(dp), parameter :: stefan_boltzmann = 5.670374419e-8_dp   ! 4. constants
    type :: surface_t                                             ! 5. derived types (Module 9)
        real(dp) :: area, emissivity
    end type surface_t
    integer :: n_calls = 0                                        ! 6. module variables (saved)

    interface conduction_flux                                     ! 7. generic interfaces
        module procedure flux_scalar, flux_array
    end interface conduction_flux

contains                                                          ! 8. procedures
    ! flux_scalar, flux_array, private helpers ...
end module heat_transfer
```

Everything before `contains` is the **specification part**; procedures come after. A module is compiled once into a `.mod` file that describes its public interface, and any program unit that `use`s it gets access to its public entities with full type checking.

## 8.2 use, only and renaming

```fortran
module geometry_constants
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: e = exp(1.0_dp)          ! Euler's number
    real(dp), parameter :: golden_ratio = (1.0_dp + sqrt(5.0_dp)) / 2.0_dp
end module geometry_constants

module electron
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: e = 1.602176634e-19_dp   ! elementary charge: same name, different meaning!
    real(dp), parameter :: m_e = 9.1093837015e-31_dp
end module electron

program renaming
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use geometry_constants, only: pi, euler => e     ! import only pi, and e under the local name euler
    use electron, only: e_charge => e, m_e           ! rename the clash
    implicit none
    print '(a, f10.7)', 'pi       = ', pi
    print '(a, f10.7)', 'euler    = ', euler
    print '(a, es15.9)', 'e_charge = ', e_charge
    print '(a, es15.9)', 'e/m_e    = ', e_charge / m_e
end program renaming
```

- `use mod` imports **all** public names; `use mod, only: a, b` imports just those. Prefer `only`: it documents where every name comes from and avoids accidental clashes when a module later adds a name.
- `local => remote` renames on import, solving clashes like the two `e`s above.
- `use, intrinsic :: iso_fortran_env` explicitly asks for the standard module, not a user module that happens to have the same name.

## 8.3 public, private and protected

Make modules **default-private** (`private` on its own line) and list the public interface explicitly. Internal helpers, work arrays and implementation details stay hidden, so you can change them without breaking any caller.

A public module **variable** can be modified by any code that uses the module. If others should read it but only the module may change it, give it the `protected` attribute:

```fortran
module counter
    implicit none
    private
    public :: tick, reset, count_value
    integer, protected :: count_value = 0           ! readable everywhere, writable only here
contains
    subroutine tick(n)
        integer, intent(in), optional :: n
        if (present(n)) then
            count_value = count_value + n
        else
            count_value = count_value + 1
        end if
    end subroutine tick

    subroutine reset()
        count_value = 0
    end subroutine reset
end module counter

program use_counter
    use counter
    implicit none
    call tick()
    call tick(5)
    print '(a, i0)', 'count = ', count_value
    call reset()
    print '(a, i0)', 'after reset = ', count_value
    ! count_value = 42      ! would be a compile-time error: count_value is protected
end program use_counter
```

**Module variables are global state.** They're saved for the whole run and shared by everything that uses the module. That's convenient for genuinely global, rarely changing data (a logger's settings, a lookup table computed once), but it makes procedures depend on hidden inputs, hinders testing and is unsafe with threads (Module 23). Prefer passing data as arguments, or bundling state into derived-type objects (Module 9).

:::quiz single
A module declares `real, public, protected :: tolerance = 1.0e-6`. Which statement is true?
- [ ] No code can change `tolerance`, not even the module's own procedures
- [x] Code that uses the module can read `tolerance`, but only procedures of the module itself can change it
- [ ] `tolerance` is a compile-time constant, like a parameter
- [ ] `protected` makes `tolerance` private
> `protected` restricts modification to the defining module. Unlike a `parameter`, it's a variable: its value can change at run time (through the module's procedures).
:::

:::exercise A logger with protected state
Write a module `logger` that keeps two **protected** public variables: `threshold` (an integer level, initially 2) and `n_written` (how many messages were printed, initially 0). Levels are 1 = debug, 2 = info, 3 = warning, 4 = error. Provide:

- `set_threshold(name)`: sets `threshold` from `'debug'`, `'info'`, `'warning'` or `'error'` (anything else leaves it unchanged);
- `log_message(level, text)`: if `level >= threshold`, prints the text prefixed by the level name in brackets (e.g. `[warning] disk almost full`) and increments `n_written`; otherwise does nothing.

Keep the level names in a **private** parameter array.

```fortran starter
module logger
    implicit none
    private
    public :: threshold, n_written, set_threshold, log_message
    integer :: threshold = 2
    integer :: n_written = 0
contains
    subroutine set_threshold(name)
        character(len=*), intent(in) :: name
        if (len(name) > 100) threshold = 0
    end subroutine set_threshold

    subroutine log_message(level, text)
        integer, intent(in) :: level
        character(len=*), intent(in) :: text
        print '(a)', text
        n_written = n_written + level
    end subroutine log_message
end module logger
```

```fortran solution
module logger
    implicit none
    private
    public :: threshold, n_written, set_threshold, log_message
    integer, protected :: threshold = 2
    integer, protected :: n_written = 0
    character(len=7), parameter :: level_names(4) = [character(len=7) :: 'debug', 'info', 'warning', 'error']
contains
    subroutine set_threshold(name)
        character(len=*), intent(in) :: name
        integer :: i
        do i = 1, size(level_names)
            if (trim(level_names(i)) == name) threshold = i
        end do
    end subroutine set_threshold

    subroutine log_message(level, text)
        integer, intent(in) :: level
        character(len=*), intent(in) :: text
        if (level < threshold .or. level > size(level_names)) return
        print '(4a)', '[', trim(level_names(level)), '] ', text
        n_written = n_written + 1
    end subroutine log_message
end module logger
```

```fortran tests
program test_logger
    use logger
    use check_mod
    implicit none
    call check_eq('default threshold is info', threshold, 2)
    call log_message(1, 'hidden debug message')
    call log_message(2, 'starting run')
    call log_message(4, 'something failed')
    call check_eq('two messages written', n_written, 2)
    call set_threshold('warning')
    call check_eq('threshold now warning', threshold, 3)
    call log_message(2, 'hidden info message')
    call log_message(3, 'disk almost full')
    call check_eq('three messages written', n_written, 3)
    call set_threshold('verbose')
    call check_eq('unknown name leaves threshold', threshold, 3)
    call check_done()
end program test_logger
```

**Line by line.** `threshold` and `n_written` are public, so the tests (and any user of the module) can read them, but `protected`, so only `set_threshold` and `log_message` can change them: a caller can't silently reset the counter. The level names are a private constant array, built with a typed array constructor `[character(len=7) :: …]` so that names of different lengths are padded to a common length. `trim(level_names(i)) == name` compares without the padding (blank-padded comparison would make `trim` unnecessary here, but it documents the intent). Messages for unknown levels are ignored rather than crashing on an out-of-range index.
:::

## 8.4 Generic interfaces

A **generic interface** gives one name to several **specific** procedures; the compiler picks the right one from the types, kinds and ranks of the actual arguments, as it does for intrinsics like `abs` and `sqrt`:

```fortran
module swapping
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: swap

    interface swap
        module procedure swap_int, swap_real, swap_char
    end interface swap

contains
    subroutine swap_int(a, b)
        integer, intent(inout) :: a, b
        integer :: t
        t = a; a = b; b = t
    end subroutine swap_int

    subroutine swap_real(a, b)
        real(dp), intent(inout) :: a, b
        real(dp) :: t
        t = a; a = b; b = t
    end subroutine swap_real

    subroutine swap_char(a, b)
        character(len=*), intent(inout) :: a, b
        character(len=max(len(a), len(b))) :: t
        t = a; a = b; b = t
    end subroutine swap_char
end module swapping

program generic_demo
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use swapping
    implicit none
    integer :: i = 1, j = 2
    real(dp) :: x = 1.5_dp, y = -2.5_dp
    character(len=5) :: s = 'left', t = 'right'
    call swap(i, j)
    call swap(x, y)
    call swap(s, t)
    print '(2i3, 2f6.1, 2(1x, a))', i, j, x, y, s, t
end program generic_demo
```

The specific procedures must be distinguishable: two specifics that could both match the same call (same types, kinds and ranks of the non-optional arguments) are a compile-time error. The specifics stay private; only the generic name is public. Module 12 extends generics to operators and to writing code once for many types.

:::exercise A generic norm
In a module `norms`, provide a generic function `norm` with three specific versions: for a `real(dp)` vector `x(:)` (Euclidean norm, √Σxᵢ²), for a `complex(dp)` vector (√Σ|zᵢ|²), and for a `real(dp)` matrix `a(:, :)` (the Frobenius norm, √Σaᵢⱼ²). Keep the specifics private; make only `norm` public. Use whole-array expressions.

```fortran starter
module norms
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: norm
contains
    pure function norm(x) result(r)
        real(dp), intent(in) :: x(:)
        real(dp) :: r
        r = sum(x)
    end function norm
end module norms
```

```fortran solution
module norms
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: norm

    interface norm
        module procedure norm_real, norm_complex, norm_matrix
    end interface norm

contains
    pure function norm_real(x) result(r)
        real(dp), intent(in) :: x(:)
        real(dp) :: r
        r = sqrt(sum(x**2))
    end function norm_real

    pure function norm_complex(z) result(r)
        complex(dp), intent(in) :: z(:)
        real(dp) :: r
        r = sqrt(sum(real(z * conjg(z), dp)))
    end function norm_complex

    pure function norm_matrix(a) result(r)
        real(dp), intent(in) :: a(:, :)
        real(dp) :: r
        r = sqrt(sum(a**2))
    end function norm_matrix
end module norms
```

```fortran tests
program test_norms
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use norms
    use check_mod
    implicit none
    real(dp) :: m(2, 2)
    m = reshape([1.0_dp, 2.0_dp, 2.0_dp, 4.0_dp], [2, 2])
    call check_close('real vector 3-4-5', norm([3.0_dp, 4.0_dp]), 5.0_dp, 1.0e-14_dp)
    call check_close('complex vector', norm([(3.0_dp, 4.0_dp), (0.0_dp, 12.0_dp)]), 13.0_dp, 1.0e-13_dp)
    call check_close('Frobenius norm', norm(m), 5.0_dp, 1.0e-14_dp)
    call check_close('empty vector', norm([real(dp) ::]), 0.0_dp, 0.0_dp)
    call check_done()
end program test_norms
```

**Line by line.** The three specifics differ in type (real or complex) or in rank (1 or 2), so every call can be resolved at compile time: `norm(m)` picks `norm_matrix` because `m` has rank 2. For complex numbers, `z * conjg(z)` is |z|², a complex number with zero imaginary part; `real(…, dp)` takes its real part with the right kind. The intrinsic `norm2` does the real cases with better protection against overflow for huge values; writing them yourself here practises generics.
:::

## 8.5 Interfaces for external procedures

Code outside any module, such as a FORTRAN 77 library (BLAS, LAPACK, old in-house routines) or a C function, has no `.mod` file. Describe it with an **interface block** so that calls are checked:

```fortran norun
module lapack_interfaces
    implicit none
    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)   ! LAPACK: solve A x = b
            integer, intent(in) :: n, nrhs, lda, ldb
            double precision, intent(inout) :: a(lda, *), b(ldb, *)
            integer, intent(out) :: ipiv(*), info
        end subroutine dgesv
    end interface
end module lapack_interfaces
```

With this module used, a call with the wrong number or type of arguments is a compile-time error. Many libraries ship such interface modules themselves (Intel MKL's `lapack95`, the `stdlib` linear-algebra modules); Module 15 calls LAPACK this way.

## 8.6 Submodules

When a module's *implementation* changes, every unit that uses it must normally be recompiled, and so on down the dependency chain: in a big code, a one-line fix can trigger a recompile of hundreds of files. **Submodules** (Fortran 2008) split a module into an **interface** (in the module) and an **implementation** (in a submodule). Code that uses the module depends only on the interface, so changing the implementation recompiles only the submodule:

```fortran
module integrator                                   ! the interface: what callers see
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: simpson

    interface
        module function simpson(f, a, b, n) result(s)     ! a separate module procedure
            interface
                pure function f(x) result(y)
                    import :: dp
                    real(dp), intent(in) :: x
                    real(dp) :: y
                end function f
            end interface
            real(dp), intent(in) :: a, b
            integer, intent(in) :: n
            real(dp) :: s
        end function simpson
    end interface
end module integrator

submodule (integrator) integrator_impl              ! the implementation, possibly in another file
    implicit none
contains
    module procedure simpson                        ! the interface is not repeated
        real(dp) :: h
        integer :: i, m
        m = n + mod(n, 2)                           ! Simpson's rule needs an even number of intervals
        h = (b - a) / m
        s = f(a) + f(b)
        do i = 1, m - 1
            s = s + merge(4.0_dp, 2.0_dp, mod(i, 2) == 1) * f(a + i * h)
        end do
        s = s * h / 3.0_dp
    end procedure simpson
end submodule integrator_impl

module test_integrands
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function cube(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = x**3
    end function cube
end module test_integrands

program use_submodule
    use integrator
    use test_integrands
    implicit none
    print '(a, f12.8)', 'Simpson, int x^3 on [0,2] (exact 4): ', simpson(cube, 0.0_dp, 2.0_dp, 10)
end program use_submodule
```

A procedure declared `module function`/`module subroutine` in an interface block is implemented in a submodule with `module procedure name`, which inherits the interface (or the full header can be repeated, which the compiler checks). Submodules can see everything in their parent module, including private entities. Simpson's rule integrates cubics exactly, so the result is exactly 4.

## 8.7 Organising a program

Modules must be compiled in dependency order, and **circular dependencies are not allowed** (module A can't use B if B uses A). This pushes you towards a **layered** design, where each layer uses only the layers below it:

:::flow A layered scientific code
kinds, constants -> [numerics: linear algebra, integrators, random numbers] -> [physics: forces, potentials, equations] -> [simulation: state, time stepping, I/O] -> main program
:::

Guidelines that scale:

- **One module per concept** (a type and its operations, a numerical method, an I/O format), in a file with the same name.
- A small `kinds` module (and maybe `constants`) at the bottom, used by everything.
- **Default private**, minimal public interface, `use …, only:` everywhere.
- Avoid module variables except for genuinely global, effectively constant data; pass state explicitly.
- If two modules need each other, the shared part probably belongs in a third, lower module.

:::quiz multi
Which practices make a large Fortran code easier to maintain?
- [x] Declaring modules `private` by default and listing the public names
- [x] Writing `use module_name, only: …`
- [ ] Putting all variables in one shared module so every routine can reach them
- [x] Moving procedure bodies into submodules so that implementation changes don't force dependents to recompile
- [ ] Making every procedure an external procedure to avoid compilation-order problems
> A "common" module of global variables recreates the problems of FORTRAN 77 COMMON blocks: hidden dependencies everywhere. External procedures lose interface checking.
:::

## Challenge questions

**1.** Module `a` uses module `b`, and a new feature requires `b` to call a routine in `a`. The compiler refuses. Why, and what are two ways out?

:::answer Answer
Modules can't have circular dependencies, because each must be compiled before the other's `.mod` exists. Options: (1) move the routine (and whatever it needs) from `a` into `b` or into a new lower-level module `c` used by both; (2) invert the dependency by passing the routine as a procedure argument (`procedure(iface) :: callback`) from `a` to `b`, so `b` only needs the abstract interface, not module `a`; (3) use a submodule of `b` that uses `a` (submodules may use modules that depend on their parent's interface).
:::

**2.** What's the difference between a `parameter` and a `protected` module variable?

:::answer Answer
A `parameter` is a compile-time constant: its value is fixed by its initialisation expression, can never change, can be used in other declarations (array sizes, kinds) and may be folded into the code by the compiler. A `protected` variable is an ordinary variable whose value can be changed at run time, but only by procedures of the module that declares it; other code can read it. Use `parameter` for physical and mathematical constants, `protected` for values computed or read at run time (e.g. settings loaded from an input file) that the rest of the program must not modify.
:::

**3.** Changing one line inside a procedure of a widely used module triggers a 20-minute rebuild. How do submodules help?

:::answer Answer
Every unit that uses a module depends on its `.mod` file. Build systems recompile dependents whenever the module is recompiled, and with some compilers the `.mod` changes even when only a procedure body changed. If the procedure bodies live in a submodule, the parent module contains only interfaces, and its `.mod` changes only when an interface changes. Editing an implementation then recompiles just the submodule, and the program is relinked. Large codes with many dependents see huge reductions in rebuild time.
:::

## Module project: a constants and units library

**Goal.** Build a small library in four modules and a driver:

- `kinds`: the working precision;
- `codata`: CODATA 2018 physical constants (exact SI values where defined), as `parameter`s;
- `units`: a generic `convert(value, from, to)` for energies in J, eV, kJ/mol, cm⁻¹, K and Hartree, with error handling for unknown units, implemented in a **submodule**;
- `atomic`: derived quantities (Bohr radius, Rydberg energy, hydrogen levels, thermal de Broglie wavelength);
- a driver that prints a table of hydrogen transitions in several units and checks known values.

:::answer Full solution with line-by-line explanation
```fortran
module kinds
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    private
    public :: dp
    integer, parameter :: dp = real64
end module kinds

module codata
    use kinds, only: dp
    implicit none
    private
    public :: c_light, h_planck, hbar, e_charge, k_boltzmann, n_avogadro, m_electron, m_proton, epsilon_0, pi
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: c_light = 299792458.0_dp            ! m/s (exact)
    real(dp), parameter :: h_planck = 6.62607015e-34_dp         ! J s (exact)
    real(dp), parameter :: hbar = h_planck / (2.0_dp * pi)
    real(dp), parameter :: e_charge = 1.602176634e-19_dp        ! C (exact)
    real(dp), parameter :: k_boltzmann = 1.380649e-23_dp        ! J/K (exact)
    real(dp), parameter :: n_avogadro = 6.02214076e23_dp        ! 1/mol (exact)
    real(dp), parameter :: m_electron = 9.1093837015e-31_dp     ! kg
    real(dp), parameter :: m_proton = 1.67262192369e-27_dp      ! kg
    real(dp), parameter :: epsilon_0 = 8.8541878128e-12_dp      ! F/m
end module codata

module units
    use kinds, only: dp
    implicit none
    private
    public :: convert, joules_per

    interface
        module function joules_per(unit) result(factor)   ! size of one 'unit' in joules
            character(len=*), intent(in) :: unit
            real(dp) :: factor
        end function joules_per
        module function convert(value, from, to) result(converted)
            real(dp), intent(in) :: value
            character(len=*), intent(in) :: from, to
            real(dp) :: converted
        end function convert
    end interface
end module units

submodule (units) units_impl
    use codata, only: e_charge, n_avogadro, h_planck, c_light, k_boltzmann, m_electron, hbar, epsilon_0, pi
    implicit none
contains
    module procedure joules_per
        real(dp) :: hartree
        hartree = m_electron * e_charge**4 / (4.0_dp * pi * epsilon_0 * hbar)**2
        select case (unit)
        case ('J')
            factor = 1.0_dp
        case ('eV')
            factor = e_charge
        case ('kJ/mol')
            factor = 1000.0_dp / n_avogadro
        case ('cm-1')                                   ! wavenumber: E = h c (100 nu~)
            factor = h_planck * c_light * 100.0_dp
        case ('K')                                      ! temperature equivalent: E = k T
            factor = k_boltzmann
        case ('Ha')
            factor = hartree
        case default
            error stop 'units: unknown energy unit "' // unit // '"'
        end select
    end procedure joules_per

    module procedure convert
        converted = value * joules_per(from) / joules_per(to)
    end procedure convert
end submodule units_impl

module atomic
    use kinds, only: dp
    use codata, only: hbar, m_electron, m_proton, e_charge, epsilon_0, pi, h_planck, k_boltzmann
    implicit none
    private
    public :: bohr_radius, rydberg_energy, hydrogen_level, de_broglie_thermal
contains
    pure function bohr_radius() result(a0)
        real(dp) :: a0
        a0 = 4.0_dp * pi * epsilon_0 * hbar**2 / (m_electron * e_charge**2)
    end function bohr_radius

    pure function rydberg_energy(nucleus_mass) result(ry)       ! in joules; optional finite nuclear mass
        real(dp), intent(in), optional :: nucleus_mass
        real(dp) :: ry, mu
        mu = m_electron
        if (present(nucleus_mass)) mu = m_electron * nucleus_mass / (m_electron + nucleus_mass)
        ry = mu * e_charge**4 / (2.0_dp * (4.0_dp * pi * epsilon_0 * hbar)**2)
    end function rydberg_energy

    pure function hydrogen_level(n) result(e)                   ! E_n = -Ry/n^2, with the reduced mass
        integer, intent(in) :: n
        real(dp) :: e
        e = -rydberg_energy(m_proton) / n**2
    end function hydrogen_level

    pure function de_broglie_thermal(mass, temperature) result(lambda)
        real(dp), intent(in) :: mass, temperature
        real(dp) :: lambda
        lambda = h_planck / sqrt(2.0_dp * pi * mass * k_boltzmann * temperature)
    end function de_broglie_thermal
end module atomic

program constants_demo
    use kinds, only: dp
    use units, only: convert
    use atomic
    use codata, only: m_electron
    implicit none
    integer :: n_upper
    real(dp) :: de

    print '(a, es13.6, a)', 'Bohr radius        = ', bohr_radius(), ' m       (5.29177e-11)'
    print '(a, f13.8, a)', 'Rydberg energy     = ', convert(rydberg_energy(), 'J', 'eV'), ' eV      (13.6056931)'
    print '(a, f13.4, a)', '1 eV in kJ/mol     = ', convert(1.0_dp, 'eV', 'kJ/mol'), '          (96.4853)'
    print '(a, f13.3, a)', '1 eV in cm-1       = ', convert(1.0_dp, 'eV', 'cm-1'), '          (8065.544)'
    print '(a, f13.2, a)', 'room temp (300 K)  = ', convert(300.0_dp, 'K', 'cm-1'), ' cm-1    (208.51)'
    print '(a, f13.6, a)', '1 Hartree          = ', convert(1.0_dp, 'Ha', 'eV'), ' eV      (27.211386)'

    print '(/, a)', 'Lyman series of hydrogen (n -> 1):'
    print '(a)', '  n   energy (eV)   wavenumber (cm-1)   wavelength (nm)'
    do n_upper = 2, 6
        de = hydrogen_level(n_upper) - hydrogen_level(1)
        print '(i3, f12.5, f18.2, f19.3)', n_upper, convert(de, 'J', 'eV'), convert(de, 'J', 'cm-1'), &
              1.0e7_dp / convert(de, 'J', 'cm-1')
    end do
    print '(/, a, es10.3, a)', 'thermal de Broglie wavelength of an electron at 300 K: ', &
          de_broglie_thermal(m_electron, 300.0_dp), ' m'
end program constants_demo
```

**Layers.** `kinds` at the bottom; `codata` uses only `kinds`; `units` and `atomic` use `codata`; the driver uses the top. Each `use` has an `only` list, so every name's origin is visible.

**Exact constants.** Since 2019 the SI fixes the values of h, e, k_B, N_A and c exactly; the electron and proton masses and ε₀ are measured. Every literal has `_dp`, so nothing is rounded to single precision (Module 2). Derived constants such as ħ and the Hartree energy are computed from these, rather than typed in, which keeps them consistent.

**The units submodule.** The module `units` contains only interfaces. The submodule implements `joules_per` with `select case` over unit names (strings work in `select case`), and `convert` multiplies by the ratio of the two units' sizes. An unknown unit stops with a message naming it. If you later add a unit or fix a factor, only the submodule recompiles.

**Physics.** `rydberg_energy` takes an optional nuclear mass for the reduced-mass correction: with infinite nuclear mass it gives 13.6057 eV; hydrogen's levels use the proton mass, which shifts them by about 0.05%. The Lyman-α line (n = 2 → 1) comes out at about 121.5 nm, matching spectroscopy. The thermal de Broglie wavelength λ = h/√(2πmk_BT) for an electron at room temperature is about 4.3 nm, much larger than atomic spacings, which is why electrons in solids must be treated quantum mechanically.

**Extensions.** Make `convert` a generic that also accepts arrays (an elemental specific); add length and pressure units; read the constants from a CODATA file at start-up into `protected` variables, so they can be updated without recompiling.
:::
