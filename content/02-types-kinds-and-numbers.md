---
title: Types, Kinds and Numbers
part: Part I · Foundations
focus: ★★★ Core
time: 8 h
summary: The five intrinsic types (integer, real, complex, logical, character); kinds and why every serious program defines a double-precision kind; iso_fortran_env and selected_real_kind; literal constants with kind suffixes and the 0.1 vs 0.1_dp trap; ranges and precision (huge, tiny, epsilon, precision, range, digits); integer overflow; mixed-mode arithmetic, integer division and type conversion functions; operator precedence and the -2**2 surprise; named constants; complex arithmetic. Project: a numerical-precision explorer that measures machine epsilon, overflow and cancellation errors for every available kind.
---

Every value in Fortran has a **type** (what kind of thing it is) and a **kind** (which hardware representation, and therefore how much range and precision). Getting kinds right is the single most important habit in numerical Fortran: a simulation silently running in single precision, or a constant typed with seven digits when sixteen were meant, can ruin results in ways that look perfectly plausible. This module makes you fluent in the types and kinds, and in the arithmetic rules that convert between them.

## 2.1 The intrinsic types

| Type | Holds | Examples of constants |
|---|---|---|
| `integer` | whole numbers | `42`, `-7`, `1000000` |
| `real` | floating-point numbers | `3.14`, `-2.5e-3`, `1.0e10` |
| `complex` | pairs of reals: re + i·im | `(1.0, -2.0)` |
| `logical` | truth values | `.true.`, `.false.` |
| `character` | text | `'hello'`, `"it's"` |

```fortran
program types
    implicit none
    integer :: n_steps = 1000
    real :: temperature = 293.15
    complex :: impedance = (50.0, -30.0)       ! 50 - 30i ohms
    logical :: converged = .false.
    character(len=20) :: material = 'silicon'  ! a fixed-length string of 20 characters

    print *, n_steps, temperature
    print *, impedance, abs(impedance)          ! abs of a complex number is its modulus
    print *, converged, .not. converged
    print *, '[', material, ']', len(material), len_trim(material)
end program types
```

`character(len=20)` is padded with blanks to 20 characters; `len_trim` ignores the trailing blanks. Strings get a whole module of their own (Module 7).

## 2.2 Kinds

`real` on its own is **default real**, almost always 32-bit IEEE single precision: about 7 significant decimal digits, range about 10⁻³⁸ to 10³⁸. That's too little for most science. A variable's **kind** chooses a different representation:

```fortran
program kinds
    use, intrinsic :: iso_fortran_env, only: int8, int16, int32, int64, real32, real64, real128
    implicit none
    integer(int64) :: atoms_in_a_mole = 602214076000000000_int64     ! too big for 32 bits
    real(real32) :: x32 = 1.0_real32 / 3.0_real32
    real(real64) :: x64 = 1.0_real64 / 3.0_real64
    real(real128) :: x128 = 1.0_real128 / 3.0_real128

    print *, 'int64:', atoms_in_a_mole
    print *, 'real32: ', x32
    print *, 'real64: ', x64
    print *, 'real128:', x128
    print *, 'kind values:', int8, int16, int32, int64, real32, real64, real128
end program kinds
```

The intrinsic module `iso_fortran_env` names kinds by their storage size: `int8`…`int64`, `real32`, `real64`, `real128`. (The numbers they hold, such as 4 and 8 with gfortran, are compiler-specific; never write `real(8)` in new code, which isn't portable.) An alternative asks for what you need and lets the compiler choose:

```fortran
program select_kind
    implicit none
    integer, parameter :: dp = selected_real_kind(p=15, r=307)  ! at least 15 digits, exponent range 10^±307
    integer, parameter :: qp = selected_real_kind(p=30)         ! at least 30 digits
    integer, parameter :: i8 = selected_int_kind(18)            ! integers up to 10^18
    real(dp) :: a = 2.0_dp
    real(qp) :: b = 2.0_qp

    print *, 'dp kind:', dp, ' sqrt(2) =', sqrt(a)
    print *, 'qp kind:', qp, ' sqrt(2) =', sqrt(b)
    print *, 'i8 kind:', i8, ' largest =', huge(1_i8)
end program select_kind
```

**The convention used in this course** (and in most modern codes): define the working precision once, in a module, and use it everywhere:

```fortran norun
module kinds
    use, intrinsic :: iso_fortran_env, only: real64, int64
    implicit none
    integer, parameter :: dp = real64          ! working precision for the whole program
    integer, parameter :: i8 = int64
end module kinds
```

Then every declaration is `real(dp) :: x` and every literal is `1.5_dp`. Switching the whole program to quad precision means changing one line.

## 2.3 The 0.1 versus 0.1_dp trap

A literal constant has a kind too. **`0.1` is a default (single-precision) real**, whatever variable you assign it to:

```fortran
program literal_trap
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: a, b, c

    a = 0.1           ! single-precision 0.1, converted to double AFTER being rounded to 7 digits
    b = 0.1_dp        ! double-precision 0.1
    c = 1.0_dp / 10   ! also correct: the arithmetic is done in double

    print '(a, f22.18)', 'a = 0.1      ', a
    print '(a, f22.18)', 'b = 0.1_dp   ', b
    print '(a, f22.18)', 'c = 1.0_dp/10', c
    print '(a, es10.2)', 'relative error of a:', abs(a - b) / b
end program literal_trap
```

`a` is wrong in the 8th significant digit: a relative error of about 10⁻⁸, a hundred million times worse than double precision promises. In a constant such as `h = 6.62607015e-34` (Planck's constant) inside a double-precision code, the same thing happens. The same goes for mathematical constants: write `pi = 4 * atan(1.0_dp)` or `acos(-1.0_dp)`, not `3.14159265358979`, which is single precision unless it ends in `_dp`.

:::warn
The compiler **does not warn** about `a = 0.1` with `-Wall` (gfortran's `-Wconversion-extra` would). It's legal, common in old code, and wrong. Train your eye: in double-precision code, every real literal needs `_dp` (or `d0` in older code: `0.1d0` is double precision).
:::

:::quiz single
In `real(real64) :: x;  x = 2.0 / 3.0`, how precise is `x`?
- [ ] Double precision, because `x` is real64
- [x] Single precision: `2.0 / 3.0` is computed in default real, then converted
- [ ] It depends on the optimisation level
- [ ] It's a compile-time error to mix kinds
> The right-hand side is evaluated using its own operands' kinds, without looking at the variable it's assigned to. Write `2.0_real64 / 3.0_real64` (or `2.0_dp / 3`).
:::

## 2.4 Range and precision

Inquiry functions describe a kind without needing a value:

```fortran
program limits
    use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
    implicit none
    print '(a, i0)',   'huge(int32)      = ', huge(1_int32)
    print '(a, i0)',   'huge(int64)      = ', huge(1_int64)
    print '(a, es13.4e3)', 'huge(real32)     = ', huge(1.0_real32)
    print '(a, es13.4e3)', 'tiny(real32)     = ', tiny(1.0_real32)       ! smallest normal positive value
    print '(a, es13.4e3)', 'epsilon(real32)  = ', epsilon(1.0_real32)    ! gap between 1 and the next real
    print '(a, i0)',   'precision(real32) = ', precision(1.0_real32)  ! decimal digits
    print '(a, es13.4e3)', 'huge(real64)     = ', huge(1.0_real64)
    print '(a, es13.4e3)', 'epsilon(real64)  = ', epsilon(1.0_real64)
    print '(a, i0)',   'precision(real64) = ', precision(1.0_real64)
    print '(a, i0)',   'range(real64)     = ', range(1.0_real64)      ! decimal exponent range
    print '(a, i0)',   'digits(real64)    = ', digits(1.0_real64)     ! binary digits in the significand
end program limits
```

**Machine epsilon** (`epsilon`) is the key number: about 1.2×10⁻⁷ in single and 2.2×10⁻¹⁶ in double precision. Every arithmetic operation may introduce a relative error of up to half of it. Module 14 shows how these errors accumulate and how to keep them small. The widget shows how a 32-bit real is stored: a sign bit, 8 exponent bits and 23 fraction bits.

:::widget floatbits value=0.1
:::

## 2.5 Integers and overflow

Integers are exact, but limited: `huge(1)` is 2,147,483,647 for default 32-bit integers. Going past it is an error the program usually **doesn't detect**:

```fortran
program overflow
    use, intrinsic :: iso_fortran_env, only: int32, int64
    implicit none
    integer(int32) :: n32
    integer(int64) :: n64
    integer :: i

    n32 = 1
    n64 = 1
    do i = 1, 20
        n32 = n32 * i
        n64 = n64 * i
    end do
    print '(a, i0)', '20! with int32: ', n32       ! garbage: the product overflowed at 13!
    print '(a, i0)', '20! with int64: ', n64       ! 2432902008176640000, correct
    print '(a, i0)', 'huge(int64):    ', huge(n64)
end program overflow
```

Integer overflow is not allowed by the standard, but gfortran doesn't check it at run time; on today's hardware the result wraps around. Count particles, grid points and loop iterations in `int64` when they could exceed two billion (a 1300³ grid already does), and use real arithmetic or `int64` for factorials and combinatorics.

:::widget intbits bits=8 value=127
:::

:::exercise Safe factorial
In a module `combinatorics`, write `factorial(n)` returning an `integer(int64)`, and `binomial(n, k)` returning the binomial coefficient C(n, k) as `integer(int64)`. `factorial` must call `error stop` for `n < 0` or `n > 20` (21! overflows int64). `binomial` must work for every `0 ≤ k ≤ n ≤ 60` without overflow: compute it as a running product `c = c * (n − k + i) / i` for `i = 1..k`, which stays an integer at every step. Use `k = min(k, n − k)` to shorten the loop.

```fortran starter
module combinatorics
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
contains
    function factorial(n) result(f)
        integer, intent(in) :: n
        integer(int64) :: f
        f = n
    end function factorial

    function binomial(n, k) result(c)
        integer, intent(in) :: n, k
        integer(int64) :: c
        c = n * k
    end function binomial
end module combinatorics
```

```fortran solution
module combinatorics
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
contains
    function factorial(n) result(f)
        integer, intent(in) :: n
        integer(int64) :: f
        integer :: i
        if (n < 0 .or. n > 20) error stop 'factorial: n must be in 0..20 for int64'
        f = 1_int64
        do i = 2, n
            f = f * i
        end do
    end function factorial

    function binomial(n, k) result(c)
        integer, intent(in) :: n, k
        integer(int64) :: c
        integer :: i, kk
        if (k < 0 .or. k > n) then
            c = 0_int64
            return
        end if
        kk = min(k, n - k)
        c = 1_int64
        do i = 1, kk
            c = c * (n - kk + i) / i      ! exact: c * (n-kk+i) is always divisible by i
        end do
    end function binomial
end module combinatorics
```

```fortran tests
program test_combinatorics
    use, intrinsic :: iso_fortran_env, only: int64
    use combinatorics
    use check_mod
    implicit none
    call check_eq('0! = 1', factorial(0), 1_int64)
    call check_eq('10! = 3628800', factorial(10), 3628800_int64)
    call check_eq('20! fits in int64', factorial(20), 2432902008176640000_int64)
    call check_eq('C(5,2) = 10', binomial(5, 2), 10_int64)
    call check_eq('C(10,0) = 1', binomial(10, 0), 1_int64)
    call check_eq('C(10,10) = 1', binomial(10, 10), 1_int64)
    call check_eq('C(52,5) poker hands', binomial(52, 5), 2598960_int64)
    call check_eq('C(60,30) without overflow', binomial(60, 30), 118264581564861424_int64)
    call check_eq('C(4,7) = 0', binomial(4, 7), 0_int64)
    call check_done()
end program test_combinatorics
```

**Line by line.** `factorial` starts from `1_int64`, so every multiplication happens in 64-bit arithmetic (`f * i` converts the default integer `i` to int64). The guard turns an overflow, which would otherwise give silent garbage, into a clear error. `binomial` never computes a factorial: after step `i`, `c` equals C(n−kk+i, i), an integer, and multiplying before dividing keeps the division exact. Choosing `kk = min(k, n−k)` uses the symmetry C(n,k) = C(n,n−k) and keeps intermediate values small; C(60,30) ≈ 1.2×10¹⁷ works, while 60! would need 82 digits.
:::

## 2.6 Arithmetic rules

**Operators and precedence** (highest first):

| Operator | Meaning | Associativity |
|---|---|---|
| `**` | exponentiation | **right to left**: `2**3**2` is `2**9` |
| `*`, `/` | multiply, divide | left to right |
| unary `+`, `-` | sign | |
| `+`, `-` | add, subtract | left to right |
| `==`, `/=`, `<`, `<=`, `>`, `>=` | comparison | |
| `.not.`, `.and.`, `.or.`, `.eqv.`, `.neqv.` | logical | |

Because unary minus binds less tightly than `**`, **`-2**2` is `-4`**, as in mathematics (−2²).

**Mixed-mode expressions** convert the "weaker" operand: integer → real → complex, and lower kind → higher kind, *for each operation separately*:

```fortran warn
program mixed
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer :: i = 7, j = 2
    real(dp) :: x

    print *, 'i / j          =', i / j                 ! 3: integer division truncates toward zero
    print *, '-7 / 2         =', -7 / 2                ! -3, not -4
    print *, 'mod(-7, 2)     =', mod(-7, 2), '  modulo(-7, 2) =', modulo(-7, 2)
    x = i / j                                          ! still 3: the division happened before conversion
    print *, 'x = i / j      =', x
    x = real(i, dp) / j                                ! 3.5
    print *, 'x = real(i)/j  =', x
    print *, '-2**2          =', -2**2
    print *, '2**3**2        =', 2**3**2
    print *, '2.0_dp**0.5_dp =', 2.0_dp**0.5_dp, ' 2**(-1) =', 2**(-1)   ! integer 2**(-1) is 0!
end program mixed
```

Note the last line: `2**(-1)` is an integer expression equal to 1/2, which truncates to **0**. gfortran warns (`-Winteger-division`) about the two cases where *both* operands are constants, because it can compute them at compile time. It says nothing about `i / j` with variables, which is where real programs get bitten.

**Conversion functions:**

| Function | Result | Example |
|---|---|---|
| `int(x)` | truncate toward zero | `int(-3.7)` = −3 |
| `nint(x)` | round to nearest integer | `nint(-3.7)` = −4, `nint(2.5)` = 3 |
| `floor(x)`, `ceiling(x)` | round down / up | `floor(-3.2)` = −4 |
| `real(i, kind)` | convert to real of that kind | `real(n, dp)` |
| `cmplx(x, y, kind)` | build a complex | `cmplx(1, 2, dp)` (always give the kind!) |
| `int(x, int64)` | convert to a given integer kind | |

`x**2` with an **integer** exponent is computed by multiplication (fast and exact for integers); `x**2.0` calls the general power function, which is slower. Always write integer exponents when the exponent is a whole number.

:::quiz multi
Which expressions have the value 3?
- [x] `7 / 2`
- [ ] `nint(3.5)`
- [x] `int(3.99)`
- [x] `floor(3.5)`
- [ ] `-7 / -2 + 1`
- [x] `ceiling(2.01)`
> `7/2` truncates to 3; `nint(3.5)` rounds half away from zero to 4; `int(3.99)` truncates to 3; `floor(3.5)` is 3; `-7/-2` is 3 (truncation toward zero of 3.5), plus 1 makes 4; `ceiling(2.01)` is 3.
:::

## 2.7 Named constants and complex numbers

A `parameter` is a named constant: its value is fixed at compile time and can't be changed. Use them for physical constants, sizes and tolerances:

```fortran
program constants_and_complex
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: hbar = 1.054571817e-34_dp     ! J s
    complex(dp), parameter :: i_unit = (0.0_dp, 1.0_dp)
    complex(dp) :: z, roots(2)
    real(dp) :: a, b, c

    z = exp(i_unit * pi)                      ! Euler: e^(i pi) = -1
    print '(a, 2f10.6)', 'exp(i*pi) = ', z
    print '(a, es12.5)', 'hbar = ', hbar

    ! roots of x^2 + 2x + 5 = 0 (complex, because b^2 - 4ac < 0)
    a = 1.0_dp; b = 2.0_dp; c = 5.0_dp
    roots(1) = (-b + sqrt(cmplx(b**2 - 4*a*c, 0.0_dp, dp))) / (2*a)
    roots(2) = (-b - sqrt(cmplx(b**2 - 4*a*c, 0.0_dp, dp))) / (2*a)
    print '(a, 2f8.3, a, 2f8.3)', 'roots: ', roots(1), '  and ', roots(2)
    print '(a, f8.3, a, f8.3)', 'modulus ', abs(roots(1)), ', argument ', atan2(aimag(roots(1)), real(roots(1)))
    print '(a, 2f8.3)', 'conjugate of root 1: ', conjg(roots(1))
end program constants_and_complex
```

`sqrt` of a **negative real** is an error (NaN), but `sqrt` of a **complex** number with negative real part is fine; that's why the discriminant is wrapped in `cmplx(…, 0.0_dp, dp)`. Always give `cmplx` its kind argument: `cmplx(x, y)` without it returns a *default* (single-precision) complex even if `x` and `y` are double.

:::exercise Quadratic roots, done properly
In a module `quadratic`, write `subroutine solve_quadratic(a, b, c, x1, x2)` with `real(dp)` inputs and `complex(dp)` outputs `x1`, `x2`, the roots of `a x² + b x + c = 0` (assume `a ≠ 0`). Use `dp = real64`. For real roots, avoid **cancellation**: compute `q = −(b + sign(√D, b))/2` with `D = b² − 4ac`, then `x1 = q/a` and `x2 = c/q` (and `x2 = 0` if `q = 0`). For complex roots (`D < 0`), return `(−b ± i√−D)/(2a)` with `x1` having the positive imaginary part.

```fortran starter
module quadratic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine solve_quadratic(a, b, c, x1, x2)
        real(dp), intent(in) :: a, b, c
        complex(dp), intent(out) :: x1, x2
        x1 = (0.0_dp, 0.0_dp)
        x2 = (0.0_dp, 0.0_dp)
    end subroutine solve_quadratic
end module quadratic
```

```fortran solution
module quadratic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine solve_quadratic(a, b, c, x1, x2)
        real(dp), intent(in) :: a, b, c
        complex(dp), intent(out) :: x1, x2
        real(dp) :: d, q

        d = b**2 - 4.0_dp * a * c
        if (d >= 0.0_dp) then
            q = -0.5_dp * (b + sign(sqrt(d), b))
            x1 = cmplx(q / a, 0.0_dp, dp)
            if (abs(q) > 0.0_dp) then
                x2 = cmplx(c / q, 0.0_dp, dp)
            else
                x2 = (0.0_dp, 0.0_dp)
            end if
        else
            x1 = cmplx(-b / (2.0_dp * a), sqrt(-d) / (2.0_dp * abs(a)), dp)
            x2 = conjg(x1)
        end if
    end subroutine solve_quadratic
end module quadratic
```

```fortran tests
program test_quadratic
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use quadratic
    use check_mod
    implicit none
    complex(dp) :: r1, r2

    call solve_quadratic(1.0_dp, -3.0_dp, 2.0_dp, r1, r2)          ! (x-1)(x-2)
    call check_close('x^2-3x+2: larger root 2', real(r1), 2.0_dp, 1.0e-12_dp)
    call check_close('x^2-3x+2: smaller root 1', real(r2), 1.0_dp, 1.0e-12_dp)

    call solve_quadratic(1.0_dp, 2.0_dp, 5.0_dp, r1, r2)           ! -1 +/- 2i
    call check_close('complex root', r1, (-1.0_dp, 2.0_dp), 1.0e-12_dp)
    call check_close('conjugate root', r2, (-1.0_dp, -2.0_dp), 1.0e-12_dp)

    call solve_quadratic(1.0_dp, 1.0e8_dp, 1.0_dp, r1, r2)         ! tiny root ~ -1e-8
    call check_close('small root without cancellation', real(r2), -1.0e-8_dp, 1.0e-20_dp)
    call check_close('large root', real(r1), -1.0e8_dp, 1.0e-4_dp)

    call solve_quadratic(2.0_dp, 0.0_dp, 0.0_dp, r1, r2)           ! double root at 0
    call check_close('double root at zero', abs(r1) + abs(r2), 0.0_dp, 1.0e-15_dp)
    call check_done()
end program test_quadratic
```

**Line by line.** The schoolbook formula `(−b + √D)/(2a)` fails badly when `b² ≫ 4ac`: `√D` is almost equal to `b`, and subtracting two nearly equal numbers loses most significant digits (**catastrophic cancellation**, Module 14). For `x² + 10⁸x + 1`, it gives the small root as about −7.5×10⁻⁹ instead of −1.0×10⁻⁸: 25% wrong. The stable version adds `b` and `sign(√D, b)`, which have the **same** sign, so no cancellation occurs; the second root then comes from Vieta's formula `x₁x₂ = c/a`. `sign(a, b)` returns `|a|` with the sign of `b`. The guard on `q` handles `b = c = 0`. For complex roots, `conjg` gives the second root exactly.
:::

## 2.8 Logical values

Logical expressions combine comparisons with `.and.`, `.or.`, `.not.`, `.eqv.` (equal) and `.neqv.` (different, i.e. exclusive or):

```fortran
program logic
    implicit none
    real :: t = 350.0, p = 1.2
    logical :: hot, high_pressure, alarm

    hot = t > 373.15
    high_pressure = p > 1.0
    alarm = hot .or. high_pressure
    print *, 'hot:', hot, ' high pressure:', high_pressure, ' alarm:', alarm
    print *, 'exactly one condition:', hot .neqv. high_pressure
end program logic
```

Two warnings. First, **never compare reals for exact equality**: `0.1 + 0.2 == 0.3` is false (Module 14); compare with a tolerance, `abs(a − b) < tol`. Second, Fortran does **not guarantee short-circuit evaluation**: in `if (i <= n .and. x(i) > 0)`, the compiler may evaluate `x(i)` even when `i > n`, which can go out of bounds. Write nested `if`s instead when the second test is only valid if the first is true.

:::quiz single
Why is `if (n > 0 .and. total / n > limit)` risky in Fortran?
- [ ] `.and.` has lower precedence than `>`
- [x] Fortran may evaluate `total / n` even when `n > 0` is false, dividing by zero
- [ ] Integer division by `n` is not allowed inside an `if`
- [ ] `.and.` only works on arrays
> Unlike C's `&&`, Fortran's `.and.` doesn't promise to skip the second operand. Use a nested `if` (or Fortran 2023's conditional expressions) when the second test depends on the first.
:::

## Challenge questions

**1.** A legacy code declares `double precision :: g` and sets `g = 9.80665`. A colleague says this is "fine, because g is double precision". Explain the problem and quantify it.

:::answer Answer
`9.80665` is a default-real (single-precision) literal, so it is first rounded to about 7 significant digits (the nearest float is 9.806650161743164…), then converted to double. `g` therefore carries an error of about 1.6×10⁻⁷, i.e. a relative error of ~1.6×10⁻⁸, about 10⁸ times larger than double precision's ~10⁻¹⁶. Fix: `g = 9.80665d0` or, with a kind parameter, `9.80665_dp`.
:::

**2.** Why do modern codes define `integer, parameter :: dp = real64` in a module instead of writing `real(8)` everywhere?

:::answer Answer
Kind numbers are compiler-specific: `8` means 8 bytes in gfortran and Intel, but some compilers (historically NAG) numbered kinds 1, 2, 3. `real64` from `iso_fortran_env` (or `selected_real_kind(15, 307)`) is portable. Defining it once in a module also makes the working precision a single point of change: switch `dp` to `real128` (or to `real32` for a performance experiment) and the whole program follows, including literals written as `1.0_dp`.
:::

**3.** A loop `do i = 1, n_cells` works for a 1000³ grid but a related computation `n_cells * 8` (bytes) comes out negative. Explain and fix.

:::answer Answer
`n_cells = 10⁹` fits in a 32-bit integer (max 2.147×10⁹), but `n_cells * 8 = 8×10⁹` doesn't: the 32-bit product overflows and wraps around to a negative number. Declare sizes and byte counts as `integer(int64)`, or convert before multiplying: `int(n_cells, int64) * 8`. Converting *after* the multiplication (`int(n_cells * 8, int64)`) is too late.
:::

## Module project: a numerical-precision explorer

**Goal.** Write a program that, for single, double and quad precision:

- prints each kind's properties (digits, epsilon, smallest and largest values);
- **measures** machine epsilon by halving a number until `1 + eps == 1`, and compares it with `epsilon()`;
- sums the harmonic series 1 + 1/2 + … + 1/n for n = 10⁷ forwards and backwards, showing that order matters in floating point;
- evaluates `1 − cos(x)` for tiny `x` directly and in the stable form `2 sin²(x/2)`, showing catastrophic cancellation;
- prints the factorial of n until integer overflow is detected, for int32 and int64.

:::answer Full solution with line-by-line explanation
```fortran
module precision_tools
    use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, qp => real128, int32, int64
    implicit none
    private
    public :: sp, dp, qp, report_kinds, measured_epsilon_sp, measured_epsilon_dp, harmonic_sp, harmonic_dp, last_factorial

contains

    subroutine report_kinds()
        print '(a)', 'kind     digits    epsilon        tiny           huge'
        print '(a, i6, 3es15.4e4)', 'real32 ', precision(1.0_sp), epsilon(1.0_sp), tiny(1.0_sp), huge(1.0_sp)
        print '(a, i6, 3es15.4e4)', 'real64 ', precision(1.0_dp), epsilon(1.0_dp), tiny(1.0_dp), huge(1.0_dp)
        print '(a, i6, 3es15.4e4)', 'real128', precision(1.0_qp), epsilon(1.0_qp), tiny(1.0_qp), huge(1.0_qp)
    end subroutine report_kinds

    function measured_epsilon_sp() result(eps)
        real(sp) :: eps, one_plus
        eps = 1.0_sp
        do
            one_plus = 1.0_sp + eps / 2
            if (.not. (one_plus > 1.0_sp)) exit     ! 1 + eps/2 rounds back to 1: eps is the gap
            eps = eps / 2
        end do
    end function measured_epsilon_sp

    function measured_epsilon_dp() result(eps)
        real(dp) :: eps, one_plus
        eps = 1.0_dp
        do
            one_plus = 1.0_dp + eps / 2
            if (.not. (one_plus > 1.0_dp)) exit
            eps = eps / 2
        end do
    end function measured_epsilon_dp

    subroutine harmonic_sp(n, forward, backward)
        integer, intent(in) :: n
        real(sp), intent(out) :: forward, backward
        integer :: k
        forward = 0.0_sp
        do k = 1, n
            forward = forward + 1.0_sp / k
        end do
        backward = 0.0_sp
        do k = n, 1, -1
            backward = backward + 1.0_sp / k
        end do
    end subroutine harmonic_sp

    subroutine harmonic_dp(n, forward, backward)
        integer, intent(in) :: n
        real(dp), intent(out) :: forward, backward
        integer :: k
        forward = 0.0_dp
        do k = 1, n
            forward = forward + 1.0_dp / k
        end do
        backward = 0.0_dp
        do k = n, 1, -1
            backward = backward + 1.0_dp / k
        end do
    end subroutine harmonic_dp

    !> largest n whose factorial fits in an integer of the given number of bits (32 or 64)
    function last_factorial(bits) result(nmax)
        integer, intent(in) :: bits
        integer :: nmax
        integer(int64) :: f, limit
        if (bits == 32) then
            limit = huge(1_int32)
        else
            limit = huge(1_int64)
        end if
        f = 1_int64
        nmax = 0
        do
            if (f > limit / (nmax + 1)) exit          ! the next multiplication would overflow
            nmax = nmax + 1
            f = f * nmax
        end do
    end function last_factorial

end module precision_tools

program precision_explorer
    use precision_tools
    implicit none
    integer, parameter :: n = 10000000
    real(sp) :: fs, bs
    real(dp) :: fd, bd, x
    real(qp) :: exact_h
    integer :: k, e

    call report_kinds()

    print '(/, a)', 'Machine epsilon, measured by halving'
    print '(a, es12.4, a, es12.4)', '  real32: ', measured_epsilon_sp(), '   epsilon() = ', epsilon(1.0_sp)
    print '(a, es12.4, a, es12.4)', '  real64: ', measured_epsilon_dp(), '   epsilon() = ', epsilon(1.0_dp)

    call harmonic_sp(n, fs, bs)
    call harmonic_dp(n, fd, bd)
    exact_h = 0.0_qp
    do k = n, 1, -1
        exact_h = exact_h + 1.0_qp / k
    end do
    print '(/, a, i0)', 'Harmonic sum H(n), n = ', n
    print '(a, f20.15)', '  real32 forwards : ', fs
    print '(a, f20.15)', '  real32 backwards: ', bs
    print '(a, f20.15)', '  real64 forwards : ', fd
    print '(a, f20.15)', '  real64 backwards: ', bd
    print '(a, f20.15)', '  real128 (exact) : ', exact_h

    print '(/, a)', 'Cancellation in 1 - cos(x):  direct versus 2 sin^2(x/2)'
    do e = 2, 10, 2
        x = 10.0_dp**(-e)
        print '(a, i2.2, 2es14.5)', '  x = 1e-', e, 1.0_dp - cos(x), 2.0_dp * sin(x / 2)**2
    end do

    print '(/, a, i0, a, i0)', 'Largest n with n! representable: int32 ', last_factorial(32), ', int64 ', last_factorial(64)
end program precision_explorer
```

**Kind report.** The format `es15.4e4` asks for a four-digit exponent field; with the plain `es13.4`, exponents beyond ±99 don't fit, so the letter `E` is dropped (`2.2251-308`), and beyond ±999 the field fills with asterisks. `precision`, `epsilon`, `tiny` and `huge` are inquiry functions: their argument only tells them which kind to describe. Quad precision (`real128`) gives about 33 digits; gfortran implements it in software, so it's roughly 10–50 times slower than double.

**Measuring epsilon.** Halve `eps` while `1 + eps/2` is still greater than 1. The loop stops at the gap between 1 and the next representable number, which is exactly `epsilon()`. Writing the test as `.not. (one_plus > 1)` avoids comparing reals for equality (which `-Wall` warns about), and storing the sum in a variable makes sure it's rounded to the declared kind.

**Harmonic series.** In single precision, summing forwards stalls: once the sum reaches about 15.4, adding `1/k` (smaller than half the gap between neighbouring reals near 15) changes nothing, and millions of terms are lost. Summing backwards adds the small terms first, while the running sum is small, and is far more accurate. In double precision the two orders agree to about 12 significant digits, and summing backwards matches the exact value to 15. The `real128` sum serves as the reference. Lesson: **add small numbers first**, and consider compensated (Kahan) summation, covered in Module 14.

**Cancellation.** For x = 10⁻⁸, `cos(x)` is `1 − 5×10⁻¹⁷`, which rounds to exactly 1 in double precision, so `1 − cos(x)` returns 0: 100% error. The identity `1 − cos x = 2 sin²(x/2)` has no subtraction of nearly equal numbers and stays accurate (≈ x²/2 = 5×10⁻¹⁷). Rewriting formulas to avoid subtracting nearly equal quantities is one of the most effective numerical techniques.

**Factorial overflow.** Testing `f > limit / (n+1)` *before* multiplying detects overflow without ever overflowing: 12! is the last factorial that fits in 32 bits and 20! in 64 bits.

**Extensions.** Add a Kahan-summation version of the harmonic sum in single precision and see how close it gets to the double-precision result; measure `tiny` by halving until underflow, and observe subnormal numbers (`x / 2` keeps getting smaller below `tiny`); time the three real kinds on a loop of a million `sqrt` calls.
:::
