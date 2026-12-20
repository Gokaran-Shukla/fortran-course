---
title: "Procedures: Functions and Subroutines"
part: Part I · Foundations
focus: ★★★ Core
time: 8 h
summary: Splitting programs into functions and subroutines; the result clause; argument association (Fortran passes by reference) and what it means for aliasing; intent(in), intent(out) and intent(inout); explicit interfaces through modules and the dangers of implicit interfaces; optional and keyword arguments; pure and elemental procedures; recursion; internal procedures and host association; the implicit save trap of initialised local variables; passing procedures as arguments with abstract interfaces. Project: a numerical calculus toolkit with central differences, Richardson extrapolation and recursive adaptive Simpson integration.
---

A **procedure** is a named piece of code that you can call: a **function** returns a value and is used inside expressions (`y = f(x)`), a **subroutine** performs an action and is invoked with `call` (`call solve(a, b, x)`). Good programs are built from small, well-named procedures with clear inputs and outputs. Fortran gives you unusually precise tools for describing those inputs and outputs (`intent`, `pure`, `elemental`, `optional`), and the compiler uses them to catch mistakes and to optimise.

## 4.1 Functions and subroutines

```fortran
module shapes
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
contains

    function sphere_volume(r) result(v)          ! a function: returns one value
        real(dp), intent(in) :: r
        real(dp) :: v
        v = 4.0_dp / 3.0_dp * pi * r**3
    end function sphere_volume

    subroutine box_properties(a, b, c, volume, area)   ! a subroutine: several outputs through arguments
        real(dp), intent(in) :: a, b, c
        real(dp), intent(out) :: volume, area
        volume = a * b * c
        area = 2.0_dp * (a*b + b*c + a*c)
    end subroutine box_properties

end module shapes

program use_shapes
    use shapes
    implicit none
    real(dp) :: v, s

    print '(a, f10.4)', 'sphere of radius 2: V = ', sphere_volume(2.0_dp)
    call box_properties(1.0_dp, 2.0_dp, 3.0_dp, v, s)
    print '(a, f6.2, a, f6.2)', 'box 1 x 2 x 3: V = ', v, ', surface = ', s
end program use_shapes
```

Use a **function** when there is one result and no side effects, so it reads like mathematics; use a **subroutine** when there are several outputs, when the main purpose is a side effect (printing, writing a file, updating state), or when the "result" is a big array updated in place. The `result(v)` clause names the function's result variable; without it, the result variable has the function's own name (old style).

## 4.2 Arguments are passed by reference

When you call a procedure, each **dummy argument** (the name in the procedure) becomes another name for the **actual argument** (the variable you passed). Nothing is copied, as a rule: the procedure works on the caller's variable directly. This is called *argument association*:

:::mem Calling swap(a, b): the dummy arguments are other names for the caller's variables
```fortran
subroutine swap(x, y)
    real, intent(inout) :: x, y
    real :: tmp
    tmp = x
    x = y
    y = tmp
end subroutine swap
! in the main program: a = 1.0; b = 2.0; call swap(a, b)
```
@ 1 | Before the call: the main program's variables a and b
stack main
  a : real = 1.0 *
  b : real = 2.0 *
@ 2 | Entering swap: x is associated with main's a, y with main's b. No values are copied.
stack main
  a : real = 1.0
  b : real = 2.0
stack swap
  x : real -> main.a *
  y : real -> main.b *
  tmp : real = ? *
@ 4 | tmp = x reads main's a through x
stack main
  a : real = 1.0
  b : real = 2.0
stack swap
  x : real -> main.a
  y : real -> main.b
  tmp : real = 1.0 *
@ 5 | x = y writes main's a
stack main
  a : real = 2.0 *
  b : real = 2.0
stack swap
  x : real -> main.a
  y : real -> main.b
  tmp : real = 1.0
@ 6 | y = tmp writes main's b
stack main
  a : real = 2.0
  b : real = 1.0 *
stack swap
  x : real -> main.a
  y : real -> main.b
  tmp : real = 1.0
@ 7 | After return, swap's frame is gone; main's variables have been swapped
stack main
  a : real = 2.0
  b : real = 1.0
:::

Two consequences:

- **Large arrays cost nothing to pass**: no copying, just a reference (with some exceptions for non-contiguous array sections, Module 6).
- **Aliasing is forbidden**: if two dummy arguments refer to the same variable (`call swap(a, a)`) and the procedure modifies either, the program is not standard-conforming and may give wrong results. This rule lets Fortran compilers optimise more aggressively than C compilers can, one reason Fortran is fast.

## 4.3 intent

Declare the **intent** of every dummy argument:

| Intent | Meaning | The compiler stops you from… |
|---|---|---|
| `intent(in)` | input only | modifying it |
| `intent(out)` | output only; **undefined on entry** | (warns if you read it before setting it) |
| `intent(inout)` | read and modified | passing a constant or expression |

```fortran error
module bank
    implicit none
contains
    subroutine apply_interest(balance, rate)
        real, intent(inout) :: balance
        real, intent(in) :: rate
        balance = balance * (1.0 + rate)
        rate = 0.0                    ! error: rate is intent(in)
    end subroutine apply_interest
end module bank

program use_bank
    use bank
    implicit none
    real :: savings = 100.0
    call apply_interest(savings, 0.05)
    print *, savings
end program use_bank
```

Remove the offending line and it works. Also try `call apply_interest(100.0, 0.05)`: passing a constant to an `intent(inout)` argument is an error, because a constant can't be modified.

:::warn
`intent(out)` means the dummy is **undefined on entry**, even if the caller's variable had a value. Never use `intent(out)` for something you need to read first, such as a counter you increment; that needs `intent(inout)`. For allocatable arrays (Module 6), `intent(out)` even deallocates the caller's array on entry.
:::

## 4.4 Explicit interfaces and why modules matter

When a procedure lives in a **module** that the caller `use`s, the caller has an **explicit interface**: the compiler knows the number, types, kinds and intents of the arguments and checks every call. A procedure written *outside* any module (an "external procedure", the FORTRAN 77 style) has an **implicit interface**: the compiler knows only its name, so mistakes go unchecked:

```fortran error
program implicit_interface
    implicit none
    real :: result
    external :: double_it               ! an external procedure: no interface known here
    call double_it(3, result)            ! wrong: passes an INTEGER where a REAL is expected
    print *, 'result =', result
end program implicit_interface

subroutine double_it(x, y)
    implicit none
    real, intent(in) :: x
    real, intent(out) :: y
    y = 2.0 * x
end subroutine double_it
```

gfortran rejects this one (`Type mismatch in argument 'x'`), but only because both program units are in the same file, so it can compare them. Put `double_it` in a separate file, compile the two files separately, and the program compiles without a word and prints a nonsense number: the bits of the integer 3 read as if they were a real. **Put every procedure in a module** (or, for libraries you can't change, write an `interface` block describing it, Module 8). This single habit eliminates a whole class of bugs that plagued older Fortran.

:::quiz single
Why does putting procedures in modules make programs safer?
- [ ] Module procedures run faster because they are inlined
- [x] Callers get an explicit interface, so the compiler checks the number, type, kind and intent of every argument
- [ ] Module procedures can't modify their arguments
- [ ] Modules hide procedures from the linker
> With an explicit interface, a wrong argument is a compile-time error. Optional arguments, keyword arguments, assumed-shape arrays, allocatable and pointer dummies all *require* an explicit interface.
:::

## 4.5 Optional and keyword arguments

```fortran
module solver_options
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    function root_sqrt(a, tol, max_iter, verbose) result(x)
        real(dp), intent(in) :: a
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: max_iter
        logical, intent(in), optional :: verbose
        real(dp) :: x, x_new, tol_
        integer :: n_max, iter
        logical :: talk

        tol_ = 1.0e-12_dp;  if (present(tol)) tol_ = tol          ! defaults for missing arguments
        n_max = 100;        if (present(max_iter)) n_max = max_iter
        talk = .false.;     if (present(verbose)) talk = verbose

        x = max(a, 1.0_dp)
        do iter = 1, n_max
            x_new = 0.5_dp * (x + a / x)
            if (talk) print '(a, i2, a, f20.15)', '  iteration ', iter, ': ', x_new
            if (abs(x_new - x) <= tol_ * x_new) exit
            x = x_new
        end do
        x = x_new
    end function root_sqrt
end module solver_options

program optional_demo
    use solver_options
    implicit none
    real(dp) :: r
    print *, root_sqrt(2.0_dp)                                  ! all defaults
    print *, root_sqrt(2.0_dp, tol=1.0e-3_dp)                   ! keyword argument
    r = root_sqrt(10.0_dp, verbose=.true., max_iter=4)          ! keywords in any order
    print *, r
end program optional_demo
```

- `present(arg)` tells whether an optional argument was passed. **Never touch an absent argument**: reading it is an error. Copy it into a local variable with a default, as above (the trailing `_` in `tol_` is a common naming convention).
- **Keyword arguments** (`tol=1.0e-3_dp`) make calls self-documenting and let you skip optional arguments in the middle. After the first keyword argument, all following ones must be keywords.
- The verbose call is assigned to `r` first and printed afterwards. Writing `print *, root_sqrt(10.0_dp, verbose=.true.)` would start a `print` on the screen and then, inside the function, start another one: **recursive I/O on the same unit**, which the standard forbids. gfortran's run-time library then hangs or stops with an error. Never call a function that does I/O from inside an I/O statement.

## 4.6 pure and elemental procedures

A **pure** procedure has no side effects: it doesn't modify global variables, do I/O, or modify its arguments (functions) except `intent(out)`/`intent(inout)` ones (subroutines). The compiler checks this. Pure procedures are safe to call in parallel and in `do concurrent` loops (Module 6), and the optimiser can reorder or skip calls freely.

An **elemental** procedure is written for scalars but can be applied to arrays of any shape, element by element, like the intrinsic `sin` or `sqrt`:

```fortran
module special_functions
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    elemental function sinc(x) result(y)          ! elemental implies pure
        real(dp), intent(in) :: x
        real(dp) :: y
        if (abs(x) < 1.0e-8_dp) then
            y = 1.0_dp - x**2 / 6.0_dp             ! Taylor series near zero avoids 0/0
        else
            y = sin(x) / x
        end if
    end function sinc

    pure function gaussian(x, mu, sigma) result(g)
        real(dp), intent(in) :: x, mu, sigma
        real(dp) :: g
        g = exp(-0.5_dp * ((x - mu) / sigma)**2) / (sigma * sqrt(2.0_dp * acos(-1.0_dp)))
    end function gaussian
end module special_functions

program elemental_demo
    use special_functions
    implicit none
    real(dp) :: x(5) = [0.0_dp, 0.5_dp, 1.0_dp, 2.0_dp, 3.14159265358979_dp]
    print '(a, 5f9.5)', 'x       = ', x
    print '(a, 5f9.5)', 'sinc(x) = ', sinc(x)          ! applied to the whole array
    print '(a, f9.5)', 'gaussian(0; 0, 1) = ', gaussian(0.0_dp, 0.0_dp, 1.0_dp)
end program elemental_demo
```

Make numerical helper functions `pure` (or `elemental` when they take scalars) by default; it costs nothing and documents and enforces that they are mathematical functions.

:::exercise An elemental function with a removable singularity
In a module `functions`, write an **elemental** function `expm1_over_x(x)` (with `dp = real64`) returning `(eˣ − 1)/x`, and its limit 1 at `x = 0`. Near zero the direct formula suffers cancellation, so for `|x| < 1e-5` use the Taylor series `1 + x/2 + x²/6`. Then write a **pure** function `mean_value(x)` taking an array `real(dp), intent(in) :: x(:)` and returning `sum(expm1_over_x(x)) / size(x)`.

```fortran starter
module functions
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    elemental function expm1_over_x(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = (exp(x) - 1.0_dp) / x
    end function expm1_over_x

    pure function mean_value(x) result(m)
        real(dp), intent(in) :: x(:)
        real(dp) :: m
        m = 0.0_dp * size(x)
    end function mean_value
end module functions
```

```fortran solution
module functions
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    elemental function expm1_over_x(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        if (abs(x) < 1.0e-5_dp) then
            y = 1.0_dp + x / 2.0_dp + x**2 / 6.0_dp
        else
            y = (exp(x) - 1.0_dp) / x
        end if
    end function expm1_over_x

    pure function mean_value(x) result(m)
        real(dp), intent(in) :: x(:)
        real(dp) :: m
        m = sum(expm1_over_x(x)) / size(x)
    end function mean_value
end module functions
```

```fortran tests
program test_functions
    use functions
    use check_mod
    implicit none
    real(dp) :: v(3)
    call check_close('limit at 0 is 1', expm1_over_x(0.0_dp), 1.0_dp, 1.0e-15_dp)
    call check_close('x = 1: e - 1', expm1_over_x(1.0_dp), exp(1.0_dp) - 1.0_dp, 1.0e-14_dp)
    call check_close('tiny x accurate', expm1_over_x(1.0e-10_dp), 1.0_dp + 5.0e-11_dp, 1.0e-15_dp)
    call check_close('x = -2', expm1_over_x(-2.0_dp), (exp(-2.0_dp) - 1.0_dp) / (-2.0_dp), 1.0e-15_dp)
    v = expm1_over_x([0.0_dp, 1.0_dp, -1.0_dp])
    call check_close('elemental on an array', v(3), 1.0_dp - exp(-1.0_dp), 1.0e-14_dp)
    call check_close('mean value', mean_value([0.0_dp, 1.0_dp]), (1.0_dp + exp(1.0_dp) - 1.0_dp) / 2.0_dp, 1.0e-14_dp)
    call check_done()
end program test_functions
```

**Line by line.** For `x = 10⁻¹⁰`, `exp(x) − 1` subtracts two numbers that agree in their first 10 digits, leaving only about 6 correct digits; divided by `x`, the result is off by about 10⁻⁷ relative. The Taylor series has no cancellation, and with `|x| < 10⁻⁵` the neglected term `x³/24` is below 10⁻¹⁶. (Fortran has no intrinsic `expm1`; in C there is one for exactly this reason.) Because `expm1_over_x` is elemental, `mean_value` applies it to the whole array in one expression. A pure function may call only pure procedures, and elemental ones are pure.
:::

## 4.7 Recursion, internal procedures and save

A **recursive** procedure calls itself. In Fortran 2018, procedures are recursive unless declared `non_recursive`, but write `recursive` explicitly for clarity and older compilers:

```fortran
module recursion
    implicit none
contains
    recursive function gcd(a, b) result(g)
        integer, intent(in) :: a, b
        integer :: g
        if (b == 0) then
            g = abs(a)
        else
            g = gcd(b, mod(a, b))         ! Euclid: gcd(a, b) = gcd(b, a mod b)
        end if
    end function gcd
end module recursion

program internal_and_save
    use recursion
    implicit none
    integer :: i

    print '(a, i0)', 'gcd(1071, 462) = ', gcd(1071, 462)
    do i = 1, 3
        call counter_demo()
    end do
    print '(a, f0.3)', 'hypotenuse via an internal function: ', hyp(3.0, 4.0)

contains

    function hyp(a, b) result(c)      ! an internal procedure: visible only inside this program
        real, intent(in) :: a, b
        real :: c
        c = sqrt(a**2 + b**2)
    end function hyp

    subroutine counter_demo()
        integer :: calls = 0          ! TRAP: initialising in the declaration implies SAVE
        integer :: fresh
        fresh = 0                     ! an assignment statement runs on every call
        calls = calls + 1
        fresh = fresh + 1
        print '(a, i0, a, i0)', 'calls = ', calls, ', fresh = ', fresh
    end subroutine counter_demo

end program internal_and_save
```

Look at `counter_demo`'s output: `calls` counts 1, 2, 3, but `fresh` is 1 every time. **Initialising a local variable in its declaration (`integer :: calls = 0`) gives it the `save` attribute**: it is initialised once, when the program starts, and keeps its value between calls. This surprises almost everyone who comes from C or Python, and it causes real bugs (a sum that keeps growing across calls). To reset a local variable on every call, **assign** it in an executable statement. If you *want* a persistent variable, say so with `integer, save :: calls = 0`.

**Internal procedures** (after `contains` in a program or procedure) can see the host's variables (*host association*). They're handy for small helpers, but a helper that silently modifies a host variable is hard to follow; pass data as arguments.

:::quiz single
A subroutine has the local declaration `real :: total = 0.0` and adds to `total` on each call. What happens on the second call?
- [ ] `total` starts again at 0.0
- [x] `total` starts with the value it had at the end of the first call
- [ ] `total` is undefined, so the result is unpredictable
- [ ] It's a compile-time error to initialise local variables
> Initialisation in a declaration implies `save`: it happens once, before the program runs, not on every call. Use `real :: total` followed by the statement `total = 0.0` to reset it each call.
:::

## 4.8 Procedures as arguments

Numerical methods (integration, root finding, ODE solvers, optimisers) need to receive the *function* to work on. Describe the required function with an **abstract interface**, and declare the dummy argument as `procedure(...)`:

```fortran
module calculus
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none

    abstract interface
        pure function real_function(x) result(y)
            import :: dp                      ! make dp visible inside the interface
            real(dp), intent(in) :: x
            real(dp) :: y
        end function real_function
    end interface

contains

    function trapezoid(f, a, b, n) result(integral)
        procedure(real_function) :: f         ! any function matching the interface
        real(dp), intent(in) :: a, b
        integer, intent(in) :: n
        real(dp) :: integral, h
        integer :: i
        h = (b - a) / n
        integral = 0.5_dp * (f(a) + f(b))
        do i = 1, n - 1
            integral = integral + f(a + i * h)
        end do
        integral = integral * h
    end function trapezoid

    pure function parabola(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = x**2
    end function parabola

    pure function bell(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = exp(-x**2)
    end function bell

end module calculus

program integrate
    use calculus
    implicit none
    integer :: n
    do n = 10, 1000, 990
        print '(a, i4, a, f14.10, a, f14.10)', 'n = ', n, ':  int x^2 on [0,1] = ', trapezoid(parabola, 0.0_dp, 1.0_dp, n), &
              '   int exp(-x^2) on [-5,5] = ', trapezoid(bell, -5.0_dp, 5.0_dp, n)
    end do
    print '(a, f14.10, a, f14.10)', 'exact:                       ', 1.0_dp / 3.0_dp, &
          '   sqrt(pi)                = ', sqrt(acos(-1.0_dp))
end program integrate
```

The error in ∫x² falls by a factor of 10⁴ (from 1.7×10⁻³ to 1.7×10⁻⁷) when `n` grows 100-fold: the trapezoid rule is second order. For the Gaussian, the same rule with n = 1000 is correct to all 10 printed digits, far better than for x², because the trapezoid rule converges exponentially fast for smooth functions that decay to zero at both ends of the interval. Module 16 explains both behaviours.

:::exercise Trapezoid integration with optional step count
In a module `integration`, define an abstract interface `integrand` for a pure function of one `real(dp)` returning `real(dp)`, and write `integrate(f, a, b, n)` using the composite trapezoid rule with an **optional** `n` (default 1000). Also provide pure test functions `square(x) = x²` and `cosine(x) = cos(x)` in the module.

```fortran starter
module integration
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function square(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = x
    end function square

    pure function cosine(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = x
    end function cosine

    function integrate(f, a, b, n) result(s)
        real(dp), external :: f
        real(dp), intent(in) :: a, b
        integer, intent(in), optional :: n
        real(dp) :: s
        s = f(a) * (b - a) * 0.0_dp
        if (present(n)) s = 0.0_dp
    end function integrate
end module integration
```

```fortran solution
module integration
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none

    abstract interface
        pure function integrand(x) result(y)
            import :: dp
            real(dp), intent(in) :: x
            real(dp) :: y
        end function integrand
    end interface

contains
    pure function square(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = x**2
    end function square

    pure function cosine(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = cos(x)
    end function cosine

    function integrate(f, a, b, n) result(s)
        procedure(integrand) :: f
        real(dp), intent(in) :: a, b
        integer, intent(in), optional :: n
        real(dp) :: s, h
        integer :: i, m
        m = 1000
        if (present(n)) m = n
        h = (b - a) / m
        s = 0.5_dp * (f(a) + f(b))
        do i = 1, m - 1
            s = s + f(a + i * h)
        end do
        s = s * h
    end function integrate
end module integration
```

```fortran tests
program test_integration
    use integration
    use check_mod
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    call check_close('int x^2 on [0,3] = 9 (default n)', integrate(square, 0.0_dp, 3.0_dp), 9.0_dp, 1.0e-4_dp)
    call check_close('int cos on [0,pi/2] = 1', integrate(cosine, 0.0_dp, pi / 2, n=2000), 1.0_dp, 1.0e-6_dp)
    call check_close('n = 1 is one trapezoid', integrate(square, 0.0_dp, 2.0_dp, 1), 4.0_dp, 1.0e-12_dp)
    call check_close('reversed limits change sign', integrate(square, 3.0_dp, 0.0_dp), -9.0_dp, 1.0e-4_dp)
    call check_done()
end program test_integration
```

**Line by line.** The abstract interface describes what any integrand must look like; `import :: dp` brings the kind parameter from the module into the interface's own scope (interfaces don't see their host's names otherwise). `procedure(integrand) :: f` gives the dummy an explicit interface, so passing a function with the wrong signature is a compile-time error (unlike `real(dp), external :: f` in the starter, which has none). The optional `n` is copied into `m` with a default. With `n = 1` the rule is a single trapezoid: `(2 − 0) × (0 + 4)/2 = 4`. Reversing `a` and `b` makes `h` negative, which correctly negates the integral.
:::

## Challenge questions

**1.** `call update(x, x)` where `subroutine update(a, b)` sets `a = 2*b; b = b + 1`. Why might different compilers or optimisation levels give different answers?

:::answer Answer
The call aliases `a` and `b` (both are `x`) while the procedure modifies them, which violates the standard's no-aliasing rule; the program is non-conforming, so any result is "allowed". The compiler assumes `a` and `b` are distinct, so it may keep `b` in a register after writing `a`, or reorder the two assignments. Depending on these choices, `x` may end as `2x+1`, `x+1` or `2x`. Fix: pass distinct variables, or copy one argument (`call update(x, (x))` makes the second argument an expression, a temporary copy).
:::

**2.** A function `energy(state)` returns correct results the first time it's called in a test, but wrong results in a loop. It contains `real(dp) :: e_sum = 0.0_dp`. Explain.

:::answer Answer
The declaration initialisation gives `e_sum` the save attribute: it starts at 0 only once, and each later call keeps adding to the previous total. Replace it with `real(dp) :: e_sum` and the executable statement `e_sum = 0.0_dp` at the start of the function. (Such a function is also impure; a `pure` function can't have saved variables, so declaring it `pure` would have made the compiler reject the bug.)
:::

**3.** Why can a numerical library promise better performance for `pure` functions passed to it, for example in a parallel integrator?

:::answer Answer
A pure function has no side effects: no I/O, no modification of global or saved state, no hidden dependencies. Calls can therefore run in any order, concurrently on many threads, be vectorised, cached or eliminated when repeated, without changing results. Without that guarantee, the library must assume each call could depend on and change shared state, which forces sequential evaluation. The compiler enforces purity, so the promise is checked rather than trusted.
:::

## Module project: a numerical calculus toolkit

**Goal.** Build a module `calc` with:

- an abstract interface for real functions;
- `derivative(f, x, h)`: the central difference `(f(x+h) − f(x−h))/(2h)`, with an optional step `h` chosen automatically as `ε^(1/3)·max(1, |x|)` when absent;
- `richardson(f, x, h)`: Richardson extrapolation `(4D(h/2) − D(h))/3`, which cancels the leading error term;
- `adaptive_simpson(f, a, b, tol)`: a **recursive** integrator that splits an interval in two until the Simpson estimates agree to the tolerance;
- a driver that tests them on `sin`, `exp` and `√x`, printing errors and the number of function evaluations.

:::answer Full solution with line-by-line explanation
```fortran
module calc
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, real_fn, derivative, richardson, adaptive_simpson, n_evals

    abstract interface
        function real_fn(x) result(y)
            import :: dp
            real(dp), intent(in) :: x
            real(dp) :: y
        end function real_fn
    end interface

    integer, save :: n_evals = 0          ! function-evaluation counter, reset by the caller

contains

    function derivative(f, x, h) result(d)
        procedure(real_fn) :: f
        real(dp), intent(in) :: x
        real(dp), intent(in), optional :: h
        real(dp) :: d, step
        if (present(h)) then
            step = h
        else
            step = epsilon(1.0_dp)**(1.0_dp / 3.0_dp) * max(1.0_dp, abs(x))
        end if
        d = (f(x + step) - f(x - step)) / (2.0_dp * step)
    end function derivative

    function richardson(f, x, h) result(d)
        procedure(real_fn) :: f
        real(dp), intent(in) :: x, h
        real(dp) :: d
        d = (4.0_dp * derivative(f, x, h / 2) - derivative(f, x, h)) / 3.0_dp
    end function richardson

    function adaptive_simpson(f, a, b, tol) result(integral)
        procedure(real_fn) :: f
        real(dp), intent(in) :: a, b, tol
        real(dp) :: integral, fa, fb, fm, whole
        fa = f(a); fb = f(b); fm = f(0.5_dp * (a + b))
        n_evals = n_evals + 3
        whole = (b - a) / 6.0_dp * (fa + 4.0_dp * fm + fb)
        integral = refine(a, b, fa, fm, fb, whole, tol, 50)
    contains
        recursive function refine(lo, hi, flo, fmid, fhi, s, eps, depth) result(r)
            real(dp), intent(in) :: lo, hi, flo, fmid, fhi, s, eps
            integer, intent(in) :: depth
            real(dp) :: r, mid, lm, rm, flm, frm, left, right
            mid = 0.5_dp * (lo + hi)
            lm = 0.5_dp * (lo + mid); rm = 0.5_dp * (mid + hi)
            flm = f(lm); frm = f(rm)
            n_evals = n_evals + 2
            left = (mid - lo) / 6.0_dp * (flo + 4.0_dp * flm + fmid)
            right = (hi - mid) / 6.0_dp * (fmid + 4.0_dp * frm + fhi)
            if (depth <= 0 .or. abs(left + right - s) <= 15.0_dp * eps) then
                r = left + right + (left + right - s) / 15.0_dp      ! Richardson correction
            else
                r = refine(lo, mid, flo, flm, fmid, left, eps / 2, depth - 1) + &
                    refine(mid, hi, fmid, frm, fhi, right, eps / 2, depth - 1)
            end if
        end function refine
    end function adaptive_simpson

end module calc

module test_functions
    use calc, only: dp
    implicit none
contains
    function f_sin(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = sin(x)
    end function f_sin
    function f_exp(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = exp(x)
    end function f_exp
    function f_sqrt(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = sqrt(x)
    end function f_sqrt
end module test_functions

program calculus_toolkit
    use calc
    use test_functions
    implicit none
    real(dp) :: h, approx
    integer :: k

    print '(a)', 'd/dx sin(x) at x = 1: error of central difference vs Richardson'
    print '(a)', '       h        central      Richardson'
    do k = 1, 6
        h = 10.0_dp**(-k)
        print '(es10.1, 2es14.3)', h, abs(derivative(f_sin, 1.0_dp, h) - cos(1.0_dp)), &
                                     abs(richardson(f_sin, 1.0_dp, h) - cos(1.0_dp))
    end do
    print '(a, es10.3)', 'automatic step: error = ', abs(derivative(f_sin, 1.0_dp) - cos(1.0_dp))

    print '(/, a)', 'Adaptive Simpson'
    n_evals = 0
    approx = adaptive_simpson(f_exp, 0.0_dp, 1.0_dp, 1.0e-10_dp)
    print '(a, es10.3, a, i0, a)', '  int exp on [0,1]:  error ', abs(approx - (exp(1.0_dp) - 1.0_dp)), &
          ' with ', n_evals, ' evaluations'
    n_evals = 0
    approx = adaptive_simpson(f_sqrt, 0.0_dp, 1.0_dp, 1.0e-10_dp)
    print '(a, es10.3, a, i0, a)', '  int sqrt on [0,1]: error ', abs(approx - 2.0_dp / 3.0_dp), &
          ' with ', n_evals, ' evaluations'
end program calculus_toolkit
```

**Central differences.** The error of `(f(x+h) − f(x−h))/2h` has two parts: truncation `≈ h²f'''/6`, which shrinks with `h`, and rounding `≈ ε|f|/h`, which *grows* as `h` shrinks, because the two function values become nearly equal and their difference is dominated by rounding. The table shows the error falling as h² until about h = 10⁻⁵, then rising again. Minimising the sum gives the optimal `h ≈ ε^(1/3)` ≈ 6×10⁻⁶, which the automatic step uses (scaled by |x| so it works for large x).

**Richardson extrapolation** combines two estimates whose errors are `c·h²` and `c·h²/4` so that the h² terms cancel, leaving an O(h⁴) error. It reaches about 10⁻¹¹ accuracy with h = 10⁻², where the plain central difference has 10⁻⁵, and 4×10⁻¹⁴ with h = 10⁻³; for smaller steps rounding takes over, exactly as for the plain formula.

**Adaptive Simpson** applies Simpson's rule to an interval and to its two halves. If they agree within `15·tol` (15 comes from the error analysis: halving the interval reduces Simpson's error by 2⁴ = 16), it accepts the more accurate estimate plus a correction; otherwise it recurses on each half with half the tolerance. The internal recursive function `refine` sees `f` through host association, and function values are passed down so that none is computed twice. For the smooth `exp`, about 130 evaluations reach full double precision; for `√x`, whose derivative is infinite at 0, the recursion automatically concentrates points near 0. The `depth` limit guarantees termination.

**`n_evals`** is a module variable with `save`, counting function evaluations: a legitimate use of saved state (and the reason these procedures aren't `pure`).

**Extensions.** Add a `second_derivative` with the step `ε^(1/4)`; use complex-step differentiation `Im(f(x + ih))/h` (exact to rounding for analytic functions) with a complex version of the interface; replace Simpson with Gauss–Kronrod rules (Module 16).
:::
