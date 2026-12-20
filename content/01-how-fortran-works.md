---
title: How Fortran Works
part: Part I · Foundations
focus: ★★★ Core
time: 7 h
summary: What Fortran is and why it still powers weather forecasts, climate models, physics and chemistry codes and the world's fastest computers; the journey from FORTRAN (1957) to Fortran 2023; your first program; how gfortran turns source code into an executable (compiling, modules, linking); free-form source rules; implicit none and why it is non-negotiable; list-directed output and input; stop and error stop; compile-time versus run-time errors and the compiler flags that catch mistakes early. Project: a projectile-motion table printer that compares a numerical trajectory with the exact one.
---

**Fortran** (from *FORmula TRANslation*) was the first widely used high-level programming language, created at IBM by John Backus's team in 1957 so that scientists could write `y = a*x**2 + b` instead of machine code. Almost seventy years later it is still the language of much of the world's large-scale scientific computing: weather and climate models (the UK Met Office Unified Model, ECMWF's IFS, WRF, CESM), materials and quantum chemistry (VASP, Quantum ESPRESSO, CP2K, CASTEP, NWChem), computational fluid dynamics, nuclear and plasma physics, and the LAPACK and BLAS libraries that sit under NumPy, MATLAB and R.

It survived because it does one thing extremely well: **turning array mathematics into fast machine code**. Modern Fortran is not the FORTRAN 77 of punched cards. It has whole-array operations, modules, dynamic memory, derived types, object-oriented programming, generic programming, C interoperability, and parallelism built into the language. This course teaches that modern language, and shows you enough of the old one to read and modernise legacy code.

## 1.1 A short history

| Standard | Year | What it added |
|---|---|---|
| FORTRAN | 1957 | the first optimising compiler: formulas, `DO` loops, arrays |
| FORTRAN 66 | 1966 | the first standard |
| FORTRAN 77 | 1978 | `IF … THEN … ELSE`, `CHARACTER` type; fixed-form source in columns 7–72 |
| **Fortran 90** | 1991 | the modern language: free-form source, **modules**, **whole-array operations**, allocatable arrays, derived types, `implicit none`, recursion, pointers |
| Fortran 95 | 1997 | `pure`/`elemental` procedures, `forall`, default initialisation |
| **Fortran 2003** | 2004 | **object-oriented programming**, **C interoperability** (`iso_c_binding`), IEEE arithmetic, stream I/O, allocatable improvements |
| **Fortran 2008** | 2010 | **coarrays** (parallel programming), **submodules**, `do concurrent`, `block`, `contiguous` |
| Fortran 2018 | 2018 | teams and collectives for coarrays, better C interop, more IEEE support |
| Fortran 2023 | 2023 | conditional expressions, enumeration types, `typeof`, more intrinsics |

Each standard kept almost all of the previous one, so a 1978 program usually still compiles today. That backward compatibility is why fifty-year-old physics codes still run, and also why Fortran has some odd corners you'll learn to avoid.

:::note
**Fortran is case-insensitive.** `PRINT`, `Print` and `print` are the same statement, and `Velocity` and `VELOCITY` are the same variable. Old code is often all capitals; modern style uses lower case for keywords. This course writes everything in lower case.
:::

## 1.2 Your first program

```fortran
program hello
    implicit none

    print *, 'Hello, world!'
    print *, 'Two plus two is', 2 + 2
    print *, 'The square root of two is', sqrt(2.0)
end program hello
```

Press **▶ Run**. Line by line:

- `program hello` starts the **main program** and gives it a name. Every executable has exactly one main program; `end program hello` ends it.
- `implicit none` switches off implicit typing (section 1.5). Put it in **every** program unit you write.
- `print *, …` writes the listed values to the screen. The `*` means **list-directed** formatting: the compiler chooses a reasonable layout. That's why `4` appears with leading spaces and `sqrt(2.0)` prints in a default format.
- `'Hello, world!'` is a **character constant**. Single and double quotes both work.
- `sqrt` is an **intrinsic function**, built into the language like `sin`, `exp`, `abs`, `max` and about 150 others.

Change the program: print your name, compute `2.0**10` (`**` is exponentiation), and print `sin(3.14159/2)`.

## 1.3 From source code to a running program

The computer can't run Fortran directly. A **compiler** translates the source into machine code. This course uses **gfortran**, the Fortran compiler of the GNU Compiler Collection, free on Linux, macOS and Windows. Others include Intel `ifx`, LLVM `flang`, NVIDIA `nvfortran`, Cray `ftn` and NAG `nagfor`.

:::flow What happens when you build a Fortran program
hello.f90 -> [gfortran -c: parse, check, optimise] -> hello.o (machine code)
physics.f90 (a module) -> [gfortran -c] -> physics.o + physics.mod (the module's interface)
hello.o + physics.o + libraries -> [linker] -> hello (executable) -> [./hello] -> output
:::

```bash
gfortran -std=f2018 -Wall -Wextra -fcheck=all -g hello.f90 -o hello    # compile and link in one step
./hello                                                                 # run it

gfortran -c physics.f90          # compile a module: produces physics.o and physics.mod
gfortran -c main.f90             # main.f90 says "use physics", so physics.mod must exist first
gfortran physics.o main.o -o sim # link the object files into one executable
```

Two facts about Fortran builds matter from the start:

1. **Modules must be compiled before the code that uses them**, because the compiler reads the `.mod` file to check every call. In a single file, put modules first. (Module 8 covers modules; Module 19 covers build tools that work out the order for you.)
2. The compiler **checks types across procedure calls** through modules. Passing a real where an integer is expected is a compile-time error, not a silent bug, if you use modules, which you always will.

**The flags used throughout this course:**

| Flag | Effect |
|---|---|
| `-std=f2018` | accept only standard Fortran 2018; reject compiler extensions |
| `-Wall -Wextra` | warn about suspicious code: unused variables, real equality tests, implicit conversions, … |
| `-fcheck=all` | add run-time checks: array bounds, unallocated arrays, invalid arguments, … |
| `-fbacktrace -g` | on a crash, print where it happened (file and line) |
| `-O0` / `-O2` / `-O3` | optimisation level: none (for debugging) up to aggressive (Module 22) |

Use the checking flags while developing; switch to `-O2` or `-O3` without `-fcheck=all` for production runs.

:::quiz single
You have `main.f90` containing `use physics` and `physics.f90` containing `module physics`. Which order works?
- [ ] `gfortran -c main.f90` then `gfortran -c physics.f90`
- [x] `gfortran -c physics.f90` then `gfortran -c main.f90`, then link both `.o` files
- [ ] Either order, because the linker sorts it out
- [ ] Only `gfortran main.f90`; the compiler finds `physics.f90` automatically
> Compiling a module produces its `.mod` file, which the compiler needs when it meets `use physics`. Linking happens later and can't help a compile step that has already failed.
:::

## 1.4 Free-form source code

Modern Fortran is written in **free form** (files ending `.f90`; the number means "free form", not "Fortran 90 only"):

```fortran
program layout
    implicit none
    real :: total, price = 2.5, tax_rate = 0.2   ! several variables in one declaration
    integer :: count = 4

    ! A comment starts with an exclamation mark and runs to the end of the line.
    total = count * price * &      ! an ampersand continues a statement on the next line
            (1 + tax_rate)
    print *, 'total =', total; print *, 'done'   ! a semicolon separates two statements on one line
end program layout
```

The rules:

- **Comments** start with `!`.
- A line can hold up to **132 characters**; end a line with `&` to continue a statement on the next one.
- Names start with a letter and contain letters, digits and underscores, up to 63 characters: `velocity_x`, `n_atoms`, `dt2`.
- Blank lines and indentation are free; use them for readability.
- **Declarations come first**, before any executable statement (the *specification part*, then the *execution part*).

Old code in **fixed form** (`.f` files, FORTRAN 77 style) follows column rules from the punched-card era: comment lines start with `C` in column 1, statements live in columns 7–72, and a character in column 6 marks a continuation. Module 21 shows how to read and convert it.

## 1.5 implicit none

Without `implicit none`, Fortran declares variables for you the first time you use them: names starting with `i`, `j`, `k`, `l`, `m` or `n` become integers and all others become reals. (Hence the old joke "GOD is REAL, unless declared INTEGER.") This saved typing in 1957 and has cost countless hours of debugging since. Watch a one-letter typo produce a wrong answer **without any error**:

```fortran warn
program typo
    ! no "implicit none": implicit typing is on
    real :: velocity, time, distance
    velocity = 12.5
    time = 4.0
    distance = velocity * tme      ! typo: "tme" is silently a new, uninitialised real
    print *, 'distance =', distance
end program typo
```

The program compiles and runs, and the result is `0.0` or garbage, depending on what happens to be in memory. Here `-Wall` happens to notice that `tme` may be used before it has a value, but you can't rely on that: the warning depends on the optimiser's analysis and disappears as soon as the misspelt variable is assigned somewhere else, read from a file or passed to a procedure. Now the same program with `implicit none`:

```fortran error
program typo
    implicit none
    real :: velocity, time, distance
    velocity = 12.5
    time = 4.0
    distance = velocity * tme
    print *, 'distance =', distance
end program typo
```

The compiler refuses: `Symbol 'tme' at (1) has no IMPLICIT type`. **Always write `implicit none`** in every program, module and (to be safe) every procedure interface. With it, every variable must be declared, and typos become compile errors.

:::quiz multi
Without `implicit none`, which statements are true?
- [x] An undeclared variable named `nstep` is an integer
- [x] An undeclared variable named `energy` is a real
- [ ] The compiler reports every undeclared variable as an error
- [x] A misspelt variable name silently creates a new variable
- [ ] Implicit typing was removed from the language in Fortran 90
> Names starting with I–N default to integer, everything else to real. Implicit typing is still legal (for backward compatibility), which is exactly why you must switch it off.
:::

## 1.6 Output and input

List-directed `print *` is quick; for control over layout, give a **format** (Module 13 covers formats fully):

```fortran
program output
    implicit none
    real :: g = 9.81
    integer :: n = 42

    print *, 'list-directed:', g, n
    print '(a, f6.3)', 'fixed, 3 decimals: ', g          ! a = character, f6.3 = real in 6 columns, 3 decimals
    print '(a, es12.4)', 'scientific:       ', g * 1.0e6   ! es = scientific notation
    print '(a, i0)', 'integer, no padding: ', n           ! i0 = integer in as few columns as needed
    print '(a, i5, a, i5)', 'two integers:', n, ' and', 2 * n
    write (*, '(a)') 'write(*, fmt) is the general form of print'
end program output
```

Reading works the same way. The program below reads values from standard input; this one comes with input already typed in the box under it:

```fortran
program read_values
    implicit none
    integer :: n_atoms
    real :: box_length, density

    read *, n_atoms
    read *, box_length
    density = n_atoms / box_length**3
    print '(a, i0, a, f0.3, a, f7.5)', 'N = ', n_atoms, ', L = ', box_length, ', density = ', density
end program read_values
```

```stdin
500
8.5
```

`read *` reads list-directed input: numbers separated by spaces, commas or new lines. Change the input and run it again.

:::note
**Integer division.** In `n_atoms / box_length**3`, an integer is divided by a real, so the integer is converted to real first and the result is real. But `7 / 2` is **3** (both integers: the fraction is discarded), and `1 / 3` is **0**. Module 2 covers these rules; for now, write `7.0 / 2` or `real(7) / 2` when you want a fraction.
:::

## 1.7 Stopping and failing

A program ends normally when it reaches `end program`. You can also stop early:

- `stop` ends the program normally (exit status 0). `stop 'message'` prints a message first.
- `error stop` ends it **abnormally**: a non-zero exit status that scripts and job schedulers can detect. `error stop 'message'` or `error stop 3` (exit status 3).

```fortran exit
program check_input
    implicit none
    real :: temperature = -300.0

    if (temperature < -273.15) then
        error stop 'temperature below absolute zero: check the input file'
    end if
    print *, 'temperature is fine'
end program check_input
```

Use `error stop` for impossible situations and bad input. A simulation that quietly carries on with nonsense values can waste days of computer time; one that stops immediately with a clear message costs seconds.

## 1.8 Compile-time and run-time errors

Errors come in two kinds:

- **Compile-time errors**: the compiler rejects the program. Syntax errors, undeclared variables, type mismatches, wrong number of arguments to a module procedure. These are the cheap ones: you can't even run the wrong program.
- **Run-time errors**: the program compiles but fails or misbehaves while running. With `-fcheck=all`, many are caught and reported with a line number instead of silently corrupting memory:

```fortran error
program out_of_bounds
    implicit none
    integer :: squares(5), i

    do i = 1, 6                ! one iteration too many
        squares(i) = i * i
    end do
    print *, squares
end program out_of_bounds
```

The run stops with `Fortran runtime error: Index '6' of dimension 1 of array 'squares' above upper bound of 5`, and the backtrace points at the line. **Without** `-fcheck=bounds`, the program would write past the end of the array into whatever memory follows, and might crash later somewhere unrelated, or worse, print plausible wrong numbers. This is why the checks stay on while you develop.

:::quiz single
Why compile with `-fcheck=all` during development but often not for production runs?
- [ ] Because the checks change the results of floating-point arithmetic
- [x] Because the run-time checks cost time; once the code is tested, the fastest build is used for long runs
- [ ] Because `-fcheck=all` is not allowed together with `-O2`
- [ ] Because production compilers don't support it
> The checks add a test to every array access and more. They don't change correct results, and they can be combined with optimisation; production builds usually drop them only for speed. Many groups run their test suite with checks on and production jobs with them off.
:::

## 1.9 Your first module and function

Real programs are split into **procedures** (functions and subroutines, Module 4) collected in **modules** (Module 8). Here's the shape you'll use for every exercise in this course: a module with the code, and a main program that uses it.

```fortran
module geometry
    implicit none
    private                       ! everything is hidden unless listed as public
    public :: circle_area, pi

    real, parameter :: pi = 3.14159265     ! a named constant

contains

    function circle_area(radius) result(area)
        real, intent(in) :: radius     ! intent(in): the function only reads its argument
        real :: area
        area = pi * radius**2
    end function circle_area

end module geometry

program use_geometry
    use geometry                  ! makes the module's public names available
    implicit none

    print *, 'area of a circle of radius 2:', circle_area(2.0)
    print *, 'pi =', pi
end program use_geometry
```

- `module geometry … contains … end module` holds named constants, variables and procedures.
- `parameter` makes a **named constant**: it can't be changed, and the compiler can use its value directly.
- `function circle_area(radius) result(area)` declares a function whose result variable is called `area`; assigning to `area` sets the return value.
- `intent(in)` promises the function won't modify `radius`; the compiler enforces it.
- In the main program, `use geometry` imports the public names, and the compiler checks every call against the function's interface.

:::exercise Temperature conversion
In a module `temperature`, write two functions: `celsius_to_fahrenheit(c)` returning `c × 9/5 + 32`, and `fahrenheit_to_kelvin(f)` returning `(f − 32) × 5/9 + 273.15`. Arguments and results are default `real`. Watch out for integer division.

```fortran starter
module temperature
    implicit none
contains
    function celsius_to_fahrenheit(c) result(f)
        real, intent(in) :: c
        real :: f
        f = 0.0
    end function celsius_to_fahrenheit

    function fahrenheit_to_kelvin(f) result(k)
        real, intent(in) :: f
        real :: k
        k = 0.0
    end function fahrenheit_to_kelvin
end module temperature
```

```fortran solution
module temperature
    implicit none
contains
    function celsius_to_fahrenheit(c) result(f)
        real, intent(in) :: c
        real :: f
        f = c * 9.0 / 5.0 + 32.0
    end function celsius_to_fahrenheit

    function fahrenheit_to_kelvin(f) result(k)
        real, intent(in) :: f
        real :: k
        k = (f - 32.0) * 5.0 / 9.0 + 273.15
    end function fahrenheit_to_kelvin
end module temperature
```

```fortran tests
program test_temperature
    use temperature
    use check_mod
    implicit none
    call check_close('water freezes: 0 C = 32 F', celsius_to_fahrenheit(0.0), 32.0, 1.0e-5)
    call check_close('water boils: 100 C = 212 F', celsius_to_fahrenheit(100.0), 212.0, 1.0e-4)
    call check_close('-40 C = -40 F', celsius_to_fahrenheit(-40.0), -40.0, 1.0e-4)
    call check_close('body temperature 37 C', celsius_to_fahrenheit(37.0), 98.6, 1.0e-4)
    call check_close('32 F = 273.15 K', fahrenheit_to_kelvin(32.0), 273.15, 1.0e-3)
    call check_close('absolute zero: -459.67 F = 0 K', fahrenheit_to_kelvin(-459.67), 0.0, 1.0e-3)
    call check_done()
end program test_temperature
```

**Line by line.** The formulas are typed almost exactly as in mathematics; that's the *formula translation* in Fortran's name. Writing the constants as reals (`9.0`, `5.0`, `32.0`) keeps every operation in real arithmetic. A tempting mistake is `c * (9 / 5)`: `9 / 5` is an integer division equal to `1`, so the result would be `c + 32`. (Written as `c * 9 / 5` it happens to work, because evaluation goes left to right and `c * 9` is already real; relying on that is fragile.) The tests compare reals with a tolerance, because single-precision reals carry only about seven significant digits (Module 2).
:::

:::exercise Leap years and day counts
In a module `calendar`, write `is_leap(year)` returning a `logical`: a year is a leap year if it is divisible by 4, except century years, which must be divisible by 400. Then write `days_in_year(year)` returning 365 or 366. Use the intrinsic `mod(a, b)` (remainder of a divided by b).

```fortran starter
module calendar
    implicit none
contains
    function is_leap(year) result(leap)
        integer, intent(in) :: year
        logical :: leap
        leap = .false.
    end function is_leap

    function days_in_year(year) result(days)
        integer, intent(in) :: year
        integer :: days
        days = 0
    end function days_in_year
end module calendar
```

```fortran solution
module calendar
    implicit none
contains
    function is_leap(year) result(leap)
        integer, intent(in) :: year
        logical :: leap
        leap = (mod(year, 4) == 0 .and. mod(year, 100) /= 0) .or. mod(year, 400) == 0
    end function is_leap

    function days_in_year(year) result(days)
        integer, intent(in) :: year
        integer :: days
        if (is_leap(year)) then
            days = 366
        else
            days = 365
        end if
    end function days_in_year
end module calendar
```

```fortran tests
program test_calendar
    use calendar
    use check_mod
    implicit none
    call check_eq('2024 is a leap year', is_leap(2024), .true.)
    call check_eq('2023 is not', is_leap(2023), .false.)
    call check_eq('1900 is not (century)', is_leap(1900), .false.)
    call check_eq('2000 is (divisible by 400)', is_leap(2000), .true.)
    call check_eq('days in 2024', days_in_year(2024), 366)
    call check_eq('days in 2100', days_in_year(2100), 365)
    call check_done()
end program test_calendar
```

**Line by line.** Fortran's logical operators are `.and.`, `.or.` and `.not.`, and its logical constants are `.true.` and `.false.`; `==` and `/=` (not equal) compare numbers. The leap-year rule is one logical expression: divisible by 4 but not by 100, or divisible by 400. `days_in_year` reuses `is_leap` rather than repeating the rule, so if the rule were wrong, there'd be one place to fix. Note that a function from the same module can be called directly.
:::

## Challenge questions

**1.** A colleague's program prints `0.0` for a velocity that should be 15. The program has no `implicit none`. What is the most likely cause, and how do you prevent it permanently?

:::answer Answer
A misspelt variable name: with implicit typing, `velocty` (say) is silently a new, uninitialised real, so a computation reads it and gets zero or garbage. Prevention: put `implicit none` in every program unit (main program, module, and interface blocks), so every variable must be declared and a typo becomes a compile-time error. Many teams also compile with `-fimplicit-none` (gfortran), which applies it everywhere.
:::

**2.** Why does Fortran need modules to be compiled before the files that use them, when C can compile files in any order?

:::answer Answer
`use mod` makes the compiler read the module's compiled interface (the `.mod` file) so that it can check every type, argument and call against the actual declarations, and so that it knows about generic names, derived types, operators and constants. C instead relies on header files that are textually included and doesn't need the other source compiled first. Fortran's approach gives stronger checking across files, at the price of a compilation order, which build tools (fpm, CMake, Make with dependency generation) work out automatically.
:::

**3.** Your simulation ran for a day and produced results, and only later you find an array index went out of bounds. Which flag would have caught it, and why might it not have been on?

:::answer Answer
`-fcheck=bounds` (part of `-fcheck=all`) checks every array index at run time and stops with the variable name and line. It is often left off in production builds because it slows array-heavy loops. A good practice is to always run the test suite, and short versions of real cases, with `-fcheck=all -g -fbacktrace`, and only switch to the optimised, unchecked build for long production runs.
:::

## Module project: a projectile-motion table

**Goal.** Write a program that:

- reads the launch speed (m/s), launch angle (degrees) and time step (s) from standard input, and stops with `error stop` if any is unreasonable;
- steps the motion forward in time with the simple update `x ← x + vx·dt`, `vy ← vy − g·dt`, `y ← y + vy·dt` until the projectile lands;
- prints a formatted table of time, position and the exact height `y(t) = v₀ sin θ · t − g t²/2`;
- reports the flight time, maximum height and range, and their errors compared with the exact formulas.

:::answer Full solution with line-by-line explanation
```fortran
module projectile
    implicit none
    private
    public :: deg_to_rad, exact_height, exact_range, exact_max_height, exact_flight_time, g

    real, parameter :: g = 9.81            ! gravitational acceleration, m/s^2
    real, parameter :: pi = 3.14159265

contains

    function deg_to_rad(degrees) result(radians)
        real, intent(in) :: degrees
        real :: radians
        radians = degrees * pi / 180.0
    end function deg_to_rad

    function exact_height(v0, theta, t) result(y)
        real, intent(in) :: v0, theta, t
        real :: y
        y = v0 * sin(theta) * t - 0.5 * g * t**2
    end function exact_height

    function exact_flight_time(v0, theta) result(t)
        real, intent(in) :: v0, theta
        real :: t
        t = 2.0 * v0 * sin(theta) / g
    end function exact_flight_time

    function exact_range(v0, theta) result(r)
        real, intent(in) :: v0, theta
        real :: r
        r = v0**2 * sin(2.0 * theta) / g
    end function exact_range

    function exact_max_height(v0, theta) result(h)
        real, intent(in) :: v0, theta
        real :: h
        h = (v0 * sin(theta))**2 / (2.0 * g)
    end function exact_max_height

end module projectile

program trajectory
    use projectile
    implicit none
    real :: v0, angle_deg, dt, theta
    real :: t, x, y, vx, vy, y_max
    integer :: step, print_every

    read *, v0, angle_deg, dt
    if (v0 <= 0.0 .or. v0 > 2000.0) error stop 'launch speed must be in (0, 2000] m/s'
    if (angle_deg <= 0.0 .or. angle_deg >= 90.0) error stop 'angle must be strictly between 0 and 90 degrees'
    if (dt <= 0.0 .or. dt > 1.0) error stop 'time step must be in (0, 1] s'

    theta = deg_to_rad(angle_deg)
    vx = v0 * cos(theta)
    vy = v0 * sin(theta)
    t = 0.0; x = 0.0; y = 0.0; y_max = 0.0
    step = 0
    print_every = max(1, nint(0.25 / dt))    ! print about every 0.25 s

    print '(a)', '     t (s)      x (m)      y (m)  exact y (m)'
    print '(a)', ' ---------  ---------  ---------  -----------'
    do
        if (mod(step, print_every) == 0) then
            print '(f10.3, 2f11.3, f13.3)', t, x, y, exact_height(v0, theta, t)
        end if
        x = x + vx * dt
        vy = vy - g * dt
        y = y + vy * dt
        t = t + dt
        step = step + 1
        y_max = max(y_max, y)
        if (y < 0.0) exit                        ! landed
    end do

    print '(/, a)', 'Summary          numerical      exact     error'
    print '(a, 3f11.3)', 'flight time (s) ', t, exact_flight_time(v0, theta), t - exact_flight_time(v0, theta)
    print '(a, 3f11.3)', 'max height (m)  ', y_max, exact_max_height(v0, theta), y_max - exact_max_height(v0, theta)
    print '(a, 3f11.3)', 'range (m)       ', x, exact_range(v0, theta), x - exact_range(v0, theta)
    print '(a, i0, a)', '(', step, ' time steps)'
end program trajectory
```

```stdin
20.0 45.0 0.01
```

**The module** collects the physics: named constants `g` and `pi` (as `parameter`s, so they can't be changed by accident), a degrees-to-radians converter (Fortran's trigonometric functions work in radians), and the exact formulas from kinematics. Only the names listed as `public` are visible to the main program.

**Input checking.** The program reads three values with one list-directed `read` (they can be on one line or several), then validates each with `error stop`. A negative time step would loop forever; an angle of 90° would never move horizontally. Rejecting bad input in the first lines saves hours later.

**The time loop** is an unbounded `do … end do` that leaves with `exit` when the projectile drops below the ground. The update order (velocity first, then position using the new velocity) is the **semi-implicit Euler** method. For orbits and oscillations, it is far more stable over long runs than updating the position with the old velocity; Module 16 explains why.

**Output.** Format strings such as `'(f10.3, 2f11.3, f13.3)'` line the columns up: `f10.3` is a real in 10 columns with 3 decimals, and `2f11.3` repeats a descriptor twice. Printing only every `print_every` steps keeps the table short whatever the time step.

**Errors.** Run it with `dt = 0.01`, then `0.005` and `0.0025`. The maximum-height error halves each time (about −0.071, −0.035, −0.018 m): the signature of a **first-order** method, whose error is proportional to `dt`. The trajectory is slightly too low, because each step moves with the velocity at the *end* of the step. The flight-time and range errors behave less tidily, because two errors compete: the low trajectory makes the projectile land early, while the loop only notices the landing at the first step *below* the ground, up to one `dt` late. Depending on where the landing falls between two steps, the errors partly cancel or add up. The cure is to interpolate the landing point between the last two steps (try it as an extension). Module 16 introduces methods whose error falls as `dt²` or `dt⁴`.

**Extensions.** Interpolate the landing time; add air resistance `−k|v|v` (no exact solution, so compare different `dt`); find the angle that maximises the range with drag by scanning angles; switch from default `real` to double precision (Module 2) and see how much the results change.
:::
