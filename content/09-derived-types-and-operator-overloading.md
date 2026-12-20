---
title: Derived Types and Operator Overloading
part: Part II · Modern Fortran
focus: ★★★ Core
time: 8 h
summary: Defining your own types: components, default initialisation, structure constructors and keyword components; arrays of types versus types of arrays and what that means for memory layout; allocatable components and automatic deep copies; parameterised derived types (kind and len parameters); type-bound procedures; overloading operators (+, *, ==, .dot.) and assignment for your types; defined I/O in brief. Project: a 3-D vector and particle library with overloaded operators, used to simulate a charged particle in electric and magnetic fields with the Boris pusher.
---

Numbers and arrays get you far, but physics has structure: a particle has a position, a velocity, a mass and a charge; a grid has dimensions, spacing and data. **Derived types** group related data under one name, and **operator overloading** lets you write `r = r + v*dt` for your own vector type just as for built-in numbers.

## 9.1 Defining and using a type

```fortran
module particles
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, particle_t

    type :: particle_t
        character(len=8) :: name = 'unnamed'        ! default initialisation
        real(dp) :: mass = 1.0_dp
        real(dp) :: charge = 0.0_dp
        real(dp) :: r(3) = 0.0_dp                   ! position
        real(dp) :: v(3) = 0.0_dp                   ! velocity
    end type particle_t
end module particles

program use_type
    use particles
    implicit none
    type(particle_t) :: p, q, cloud(3)
    integer :: i

    p%name = 'proton'                                ! % selects a component
    p%mass = 1836.15_dp
    p%charge = 1.0_dp
    p%v = [0.0_dp, 0.0_dp, 1.0e-3_dp]

    q = particle_t(name='electron', mass=1.0_dp, charge=-1.0_dp)   ! structure constructor, keyword form
    cloud = particle_t()                                            ! all defaults
    do i = 1, 3
        cloud(i)%r(1) = real(i, dp)
    end do

    print '(2a, f10.2, f6.1)', 'p: ', p%name, p%mass, p%charge
    print '(2a, f10.2, f6.1)', 'q: ', q%name, q%mass, q%charge
    print '(a, 3f5.1)', 'x coordinates of the cloud: ', cloud%r(1)  ! a component of an array of types
    print '(a, es10.3)', 'kinetic energy of p: ', 0.5_dp * p%mass * sum(p%v**2)
end program use_type
```

- Components are accessed with `%`. Components may have **default values**; variables of the type start with them.
- The **structure constructor** `particle_t(…)` builds a value; arguments may be positional or keyword, and components with defaults may be omitted.
- `cloud%r(1)` is an array made of one component of every element: you can treat a component across an array of types as an array, but it's **strided** in memory (see 9.2).
- Assignment `q = p` copies every component.

## 9.2 Array of structures or structure of arrays?

There are two ways to store N particles:

```fortran norun
type(particle_t) :: particles(n)      ! array of structures (AoS): p(i)%r, p(i)%v, ... together

type :: particle_set_t                ! structure of arrays (SoA): all x together, all vx together
    real(dp), allocatable :: r(:, :)  ! r(3, n)
    real(dp), allocatable :: v(:, :)
    real(dp), allocatable :: mass(:)
end type particle_set_t
```

In **AoS**, everything about one particle is contiguous, which suits code that handles one particle at a time and makes it easy to add or remove particles. In **SoA**, each quantity is a contiguous array, which suits whole-array operations and vectorisation: `set%r = set%r + set%v * dt` streams through memory with stride 1 and no wasted bytes, while the same update over an AoS loads names, masses and charges into cache only to skip them. Performance-critical inner loops in simulation codes usually use SoA (Module 22 measures the difference). A practical middle ground is SoA inside a type, exactly like `particle_set_t`.

:::mem A particle in memory (array of structures)
```fortran
type(particle_t) :: cloud(2)
cloud(2)%v(1) = 0.5_dp
```
@ 2 | Each element holds all its components contiguously, so cloud%v(1) strides over the others
stack main
  cloud_1 : particle_t = name | mass | charge | r(1:3) | v(1:3)
  cloud_2 : particle_t = name | mass | charge | r(1:3) | v = (0.5, 0, 0) *
:::

## 9.3 Allocatable components and copies

Components can be `allocatable`, which makes types with run-time-sized data easy. Assignment of such a type is a **deep copy**: the target gets its own new allocation, and deallocation is automatic when the variable goes out of scope.

```fortran
module grids
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    type :: grid_t
        integer :: nx = 0, ny = 0
        real(dp) :: dx = 1.0_dp
        real(dp), allocatable :: f(:, :)
    end type grid_t
contains
    function new_grid(nx, ny, dx) result(g)
        integer, intent(in) :: nx, ny
        real(dp), intent(in) :: dx
        type(grid_t) :: g
        g%nx = nx
        g%ny = ny
        g%dx = dx
        allocate (g%f(nx, ny), source=0.0_dp)
    end function new_grid
end module grids

program deep_copy
    use grids
    implicit none
    type(grid_t) :: a, b
    a = new_grid(4, 3, 0.1_dp)
    b = a                                  ! deep copy: b%f is a separate array
    b%f(1, 1) = 99.0_dp
    print '(a, f5.1, a, f5.1)', 'a%f(1,1) = ', a%f(1, 1), '   b%f(1,1) = ', b%f(1, 1)
    print '(a, l1)', 'b%f allocated: ', allocated(b%f)
end program deep_copy
```

A `pointer` component, in contrast, is copied **shallowly**: both copies point to the same target (Module 11). Prefer allocatable components unless you need sharing or linked structures.

:::quiz single
`type :: t; real, allocatable :: x(:); end type`. After `a%x = [1., 2., 3.]`, `b = a` and `b%x(1) = 0.`, what is `a%x(1)`?
- [x] 1.0, because assignment copies the allocatable component deeply
- [ ] 0.0, because a and b share the same array
- [ ] Undefined, because b%x was never allocated
- [ ] It's a compile-time error to assign types with allocatable components
> Intrinsic assignment of a derived type allocates b%x (if needed) and copies the data; the two arrays are independent. Pointer components would be shared instead.
:::

## 9.4 Parameterised derived types

A **parameterised derived type** has `kind` parameters (fixed at compile time, e.g. the precision) and `len` parameters (sizes, possibly set at run time):

```fortran
module matrices
    use, intrinsic :: iso_fortran_env, only: real32, real64
    implicit none
    type :: matrix_t(wp, n, m)
        integer, kind :: wp = real64              ! precision: a compile-time parameter
        integer, len :: n, m                      ! dimensions: may be run-time values
        real(wp) :: a(n, m)
    end type matrix_t
end module matrices

program pdt_demo
    use matrices
    implicit none
    type(matrix_t(real64, 2, 3)) :: big
    type(matrix_t(real32, 2, 2)) :: small
    big%a = 1.0_real64
    small%a = reshape([1.0, 2.0, 3.0, 4.0], [2, 2])
    print '(a, 2i3, a, i0)', 'big: shape', shape(big%a), ', kind ', kind(big%a)
    print '(a, 2i3, a, i0)', 'small: shape', shape(small%a), ', kind ', kind(small%a)
end program pdt_demo
```

Parameterised derived types are elegant but have historically been one of the buggiest parts of Fortran compilers, especially with `len` parameters and allocatable variables. Many production codes use a plain type with allocatable components (9.3) and, for precision, generic interfaces or a project-wide kind parameter instead. Use them, but test your compiler.

## 9.5 Type-bound procedures

Procedures can be **bound** to a type and called with `object%procedure(…)`; the object is passed automatically as the first argument (the "passed-object" dummy, declared `class(type_name)`):

```fortran
module accounts
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: running_stats_t

    type :: running_stats_t                     ! Welford's online mean and variance
        integer :: n = 0
        real(dp) :: mean = 0.0_dp, m2 = 0.0_dp
    contains
        procedure :: add
        procedure :: variance
    end type running_stats_t

contains
    subroutine add(self, x)
        class(running_stats_t), intent(inout) :: self
        real(dp), intent(in) :: x
        real(dp) :: delta
        self%n = self%n + 1
        delta = x - self%mean
        self%mean = self%mean + delta / self%n
        self%m2 = self%m2 + delta * (x - self%mean)
    end subroutine add

    pure function variance(self) result(var)
        class(running_stats_t), intent(in) :: self
        real(dp) :: var
        var = 0.0_dp
        if (self%n > 1) var = self%m2 / (self%n - 1)
    end function variance
end module accounts

program welford
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use accounts
    implicit none
    type(running_stats_t) :: s
    integer :: i
    do i = 1, 10
        call s%add(real(i, dp))
    end do
    print '(a, i0, a, f6.3, a, f8.4)', 'n = ', s%n, ', mean = ', s%mean, ', variance = ', s%variance()
end program welford
```

Welford's algorithm updates the mean and the sum of squared deviations one sample at a time, with no need to store the data and without the cancellation of the naive Σx² − n·mean² formula (Module 14). Type-bound procedures are the foundation of object-oriented Fortran (Module 10).

:::quiz single
A type `particle_t` has components `r(3)`, `v(3)` and `mass`. With `type(particle_t) :: p(1000)`, what is `p%mass`?
- [x] A rank-1 array of 1000 masses that can be used in expressions, though its elements are not contiguous in memory
- [ ] A compile-time error, because `%` can only be applied to a scalar
- [ ] The mass of the first particle
- [ ] A pointer to a separate array of masses stored with the type
> A component of an array of structures is an array, so `sum(p%mass)` works. Its elements are separated by the size of a whole `particle_t`, which is why such expressions are strided.
:::

## 9.6 Overloading operators and assignment

An `interface operator(+)` makes `+` work for your types; you can also define new named operators such as `.dot.` and `.cross.`. Inside a type, `generic :: operator(+) => add_vec` binds the operator to the type so it travels with it:

```fortran
module vectors
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, vec3, operator(.dot.), operator(.cross.), norm

    type :: vec3
        real(dp) :: x = 0.0_dp, y = 0.0_dp, z = 0.0_dp
    contains
        procedure, private :: add, sub, scale_right
        procedure, private, pass(a) :: scale_left       ! the object is the 2nd argument
        generic :: operator(+) => add
        generic :: operator(-) => sub
        generic :: operator(*) => scale_right, scale_left
    end type vec3

    interface operator(.dot.)
        module procedure dot
    end interface
    interface operator(.cross.)
        module procedure cross
    end interface

contains
    elemental function add(a, b) result(c)
        class(vec3), intent(in) :: a
        type(vec3), intent(in) :: b
        type(vec3) :: c
        c = vec3(a%x + b%x, a%y + b%y, a%z + b%z)
    end function add

    elemental function sub(a, b) result(c)
        class(vec3), intent(in) :: a
        type(vec3), intent(in) :: b
        type(vec3) :: c
        c = vec3(a%x - b%x, a%y - b%y, a%z - b%z)
    end function sub

    elemental function scale_right(a, s) result(c)          ! vec * scalar
        class(vec3), intent(in) :: a
        real(dp), intent(in) :: s
        type(vec3) :: c
        c = vec3(s * a%x, s * a%y, s * a%z)
    end function scale_right

    elemental function scale_left(s, a) result(c)           ! scalar * vec: the object is the 2nd argument
        real(dp), intent(in) :: s
        class(vec3), intent(in) :: a
        type(vec3) :: c
        c = vec3(s * a%x, s * a%y, s * a%z)
    end function scale_left

    elemental real(dp) function dot(a, b)
        type(vec3), intent(in) :: a, b
        dot = a%x * b%x + a%y * b%y + a%z * b%z
    end function dot

    elemental function cross(a, b) result(c)
        type(vec3), intent(in) :: a, b
        type(vec3) :: c
        c = vec3(a%y * b%z - a%z * b%y, a%z * b%x - a%x * b%z, a%x * b%y - a%y * b%x)
    end function cross

    elemental real(dp) function norm(a)
        type(vec3), intent(in) :: a
        norm = sqrt(a .dot. a)
    end function norm
end module vectors

program operators_demo
    use vectors
    implicit none
    type(vec3) :: ex, ey, ez, v
    ex = vec3(1.0_dp, 0.0_dp, 0.0_dp)
    ey = vec3(0.0_dp, 1.0_dp, 0.0_dp)
    ez = ex .cross. ey
    v = 2.0_dp * ex + ey * 3.0_dp - ez
    print '(a, 3f6.2)', 'ex x ey = ', ez
    print '(a, 3f6.2)', 'v       = ', v
    print '(a, f8.4)', '|v|     = ', norm(v)
    print '(a, f8.4)', 'v . ez  = ', v .dot. ez
    print '(a, es9.2)', '|ez - (0,0,1)| = ', norm(ez - vec3(0.0_dp, 0.0_dp, 1.0_dp))
end program operators_demo
```

Points to note:

- `scalar * vector` and `vector * scalar` are different argument orders and need two specifics. A type-bound procedure normally receives the object as its **first** argument; `pass(a)` names a different dummy as the passed object, which `scale_left` needs.
- We define no `==` for `vec3`: exact equality of computed reals is fragile (Module 14), and gfortran's `-Wcompare-reals` warns about it. Compare `norm(a - b)` with a tolerance instead.
- **Named operators** (`.dot.`, `.cross.`) have the lowest precedence of all operators when used as binary operators, so `a .dot. b + c` means `a .dot. (b + c)`. Use parentheses.
- Making the operator functions `elemental` means they also work on **arrays** of `vec3` automatically.
- `print '(3f6.2)', v` prints the components in order: list items expand derived types component by component (unless the type has allocatable or pointer components; then you need defined I/O, below).

**Defined assignment** (`generic :: assignment(=) => …`) overrides `=` for a type, for example to assign a real array to a `vec3`. It's rarely needed now that allocatable components are copied correctly by intrinsic assignment.

**Defined I/O** lets `print *, obj` and `write(…, '(DT)') obj` call your own formatting procedure (`generic :: write(formatted) => write_vec`), which is handy for printing complex types; gfortran supports it, but the details are fiddly and best looked up when needed.

:::exercise A rational-number type
Write a module `rationals` with a type `rational_t` holding integers `num` and `den`, always stored in **lowest terms** with a **positive denominator**. Provide:

- `rational(n, d)`: a function returning the normalised value (it should stop with `error stop` if `d == 0`);
- operators `+`, `*` and `==` for two rationals;
- a function `to_real(q)` returning the value as a `real(dp)`.

Normalise with the greatest common divisor (write a small `gcd` with Euclid's algorithm).

```fortran starter
module rationals
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: rational_t, rational, to_real, operator(+), operator(*), operator(==)

    type :: rational_t
        integer :: num = 0, den = 1
    end type rational_t

    interface operator(+)
        module procedure add
    end interface
    interface operator(*)
        module procedure mul
    end interface
    interface operator(==)
        module procedure eq
    end interface

contains
    function rational(n, d) result(q)
        integer, intent(in) :: n, d
        type(rational_t) :: q
        q%num = n
        q%den = d
    end function rational

    function add(a, b) result(c)
        type(rational_t), intent(in) :: a, b
        type(rational_t) :: c
        c = rational(a%num + b%num, a%den + b%den)
    end function add

    function mul(a, b) result(c)
        type(rational_t), intent(in) :: a, b
        type(rational_t) :: c
        c = rational(a%num * b%num, a%den)
    end function mul

    logical function eq(a, b)
        type(rational_t), intent(in) :: a, b
        eq = a%num == b%num
    end function eq

    real(dp) function to_real(q)
        type(rational_t), intent(in) :: q
        to_real = q%num
    end function to_real
end module rationals
```

```fortran solution
module rationals
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: rational_t, rational, to_real, operator(+), operator(*), operator(==)

    type :: rational_t
        integer :: num = 0, den = 1
    end type rational_t

    interface operator(+)
        module procedure add
    end interface
    interface operator(*)
        module procedure mul
    end interface
    interface operator(==)
        module procedure eq
    end interface

contains
    pure recursive integer function gcd(a, b) result(g)
        integer, intent(in) :: a, b
        if (b == 0) then
            g = abs(a)
        else
            g = gcd(b, mod(a, b))
        end if
    end function gcd

    function rational(n, d) result(q)
        integer, intent(in) :: n, d
        type(rational_t) :: q
        integer :: g
        if (d == 0) error stop 'rational: zero denominator'
        g = gcd(n, d)                         ! never 0, because d /= 0
        q%num = n / g
        q%den = d / g
        if (q%den < 0) then                   ! keep the sign in the numerator
            q%num = -q%num
            q%den = -q%den
        end if
    end function rational

    function add(a, b) result(c)
        type(rational_t), intent(in) :: a, b
        type(rational_t) :: c
        c = rational(a%num * b%den + b%num * a%den, a%den * b%den)
    end function add

    function mul(a, b) result(c)
        type(rational_t), intent(in) :: a, b
        type(rational_t) :: c
        c = rational(a%num * b%num, a%den * b%den)
    end function mul

    logical function eq(a, b)
        type(rational_t), intent(in) :: a, b
        eq = a%num == b%num .and. a%den == b%den      ! valid because both are normalised
    end function eq

    real(dp) function to_real(q)
        type(rational_t), intent(in) :: q
        to_real = real(q%num, dp) / real(q%den, dp)
    end function to_real
end module rationals
```

```fortran tests
program test_rationals
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use rationals
    use check_mod
    implicit none
    type(rational_t) :: q
    q = rational(6, -8)
    call check_eq('6/-8 numerator', q%num, -3)
    call check_eq('6/-8 denominator', q%den, 4)
    q = rational(1, 2) + rational(1, 3)
    call check_eq('1/2 + 1/3 = 5/6 (num)', q%num, 5)
    call check_eq('1/2 + 1/3 = 5/6 (den)', q%den, 6)
    call check('2/3 * 3/4 == 1/2', rational(2, 3) * rational(3, 4) == rational(1, 2))
    call check('1/3 + 2/3 == 1/1', rational(1, 3) + rational(2, 3) == rational(5, 5))
    call check_close('to_real(7/8)', to_real(rational(7, 8)), 0.875_dp, 1.0e-15_dp)
    call check('0/5 normalises to 0/1', rational(0, 5) == rational(0, 1))
    call check_done()
end program test_rationals
```

**Line by line.** Every rational passes through the constructor `rational`, which divides by the GCD and moves any minus sign to the numerator. That **invariant** (always lowest terms, positive denominator) makes `==` a simple component comparison: 2/4 and 1/2 are stored identically. Addition uses a/b + c/d = (ad + cb)/bd and lets the constructor reduce. `gcd` is Euclid's algorithm written recursively (Module 4); `gcd(0, d)` is `|d|`, so 0/5 becomes 0/1. Real code would also guard against integer overflow in the products, for example by reducing before multiplying or using 64-bit integers.
:::

:::exercise Polynomials with an allocatable component
In a module `polys`, a type `poly_t` stores the coefficients `c(0:n)` of p(x) = c₀ + c₁x + … + cₙxⁿ in an **allocatable** component. Write:

- `operator(+)` for two polynomials of possibly different degrees (the result has the larger degree);
- `operator(*)` for two polynomials (the product has degree n + m; cₖ = Σᵢ aᵢ b₍ₖ₋ᵢ₎);
- a function `eval(p, x)` using **Horner's rule**: p(x) = c₀ + x(c₁ + x(c₂ + …)).

```fortran starter
module polys
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, poly_t, eval, operator(+), operator(*)

    type :: poly_t
        real(dp), allocatable :: c(:)       ! c(0:n)
    end type poly_t

    interface operator(+)
        module procedure add
    end interface
    interface operator(*)
        module procedure mul
    end interface

contains
    function add(a, b) result(r)
        type(poly_t), intent(in) :: a, b
        type(poly_t) :: r
        r = a
        if (size(b%c) < 0) r = b
    end function add

    function mul(a, b) result(r)
        type(poly_t), intent(in) :: a, b
        type(poly_t) :: r
        r = a
        if (size(b%c) < 0) r = b
    end function mul

    real(dp) function eval(p, x)
        type(poly_t), intent(in) :: p
        real(dp), intent(in) :: x
        eval = sum(p%c) + 0 * x
    end function eval
end module polys
```

```fortran solution
module polys
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, poly_t, eval, operator(+), operator(*)

    type :: poly_t
        real(dp), allocatable :: c(:)       ! c(0:n)
    end type poly_t

    interface operator(+)
        module procedure add
    end interface
    interface operator(*)
        module procedure mul
    end interface

contains
    function add(a, b) result(r)
        type(poly_t), intent(in) :: a, b
        type(poly_t) :: r
        integer :: na, nb
        na = ubound(a%c, 1)
        nb = ubound(b%c, 1)
        allocate (r%c(0:max(na, nb)), source=0.0_dp)
        r%c(0:na) = a%c
        r%c(0:nb) = r%c(0:nb) + b%c
    end function add

    function mul(a, b) result(r)
        type(poly_t), intent(in) :: a, b
        type(poly_t) :: r
        integer :: i, na, nb
        na = ubound(a%c, 1)
        nb = ubound(b%c, 1)
        allocate (r%c(0:na + nb), source=0.0_dp)
        do i = 0, na
            r%c(i:i + nb) = r%c(i:i + nb) + a%c(i) * b%c      ! add a_i x^i * b(x)
        end do
    end function mul

    real(dp) function eval(p, x)
        type(poly_t), intent(in) :: p
        real(dp), intent(in) :: x
        integer :: k
        eval = 0.0_dp
        do k = ubound(p%c, 1), 0, -1
            eval = eval * x + p%c(k)
        end do
    end function eval
end module polys
```

```fortran tests
program test_polys
    use polys
    use check_mod
    implicit none
    type(poly_t) :: p, q, r
    allocate (p%c(0:1), source=[1.0_dp, 1.0_dp])                  ! 1 + x
    allocate (q%c(0:2), source=[-1.0_dp, 0.0_dp, 2.0_dp])         ! -1 + 2x^2
    r = p + q
    call check_eq('degree of sum', ubound(r%c, 1), 2)
    call check_close('sum coefficients', r%c, [0.0_dp, 1.0_dp, 2.0_dp], 1.0e-15_dp)
    r = p * p
    call check_close('(1+x)^2 coefficients', r%c, [1.0_dp, 2.0_dp, 1.0_dp], 1.0e-15_dp)
    r = p * q
    call check_eq('degree of product', ubound(r%c, 1), 3)
    call check_close('(1+x)(2x^2-1) at x = 2', eval(r, 2.0_dp), 21.0_dp, 1.0e-12_dp)
    call check_close('Horner at x = -1.5', eval(q, -1.5_dp), 3.5_dp, 1.0e-14_dp)
    call check_done()
end program test_polys
```

**Line by line.** Each result allocates its own coefficient array with lower bound 0, so the degree is simply `ubound(…, 1)`. Addition copies the first polynomial into a zero array of the larger degree, then adds the second over its own range. Multiplication adds aᵢxⁱ·b(x) for each i: a slice of length nb + 1 starting at position i. Horner's rule evaluates a degree-n polynomial with n multiplications and n additions, and it is more accurate than summing cₖxᵏ term by term. Because the component is allocatable, `r = p * q` reallocates `r%c` to the right size automatically, and nothing needs freeing.
:::

## Challenge questions

**1.** Why is `a .dot. b + c .dot. d` probably not what the author meant, and how should it be written?

:::answer Answer
User-defined binary operators have the lowest precedence, below `+`. So the expression parses as `a .dot. (b + c) .dot. d`, and since named binary operators of equal precedence associate left to right, as `(a .dot. (b + c)) .dot. d`, which is a dot product of a real with a vector: a compile-time error, or a different result if such an operator exists. Write `(a .dot. b) + (c .dot. d)`.
:::

**2.** A particle simulation stores `type(particle_t) :: p(n)` with 15 components per particle and spends most of its time in `p%r = p%r + p%v * dt`. Why might converting to a structure of arrays make this loop several times faster?

:::answer Answer
With an array of structures, the positions and velocities of consecutive particles are separated by all the other components (name, mass, charge, …), so the update touches memory with a large stride: each cache line brought in contains mostly data the loop doesn't need, and the compiler can't easily vectorise the strided access. With a structure of arrays, `r(:, :)` and `v(:, :)` are contiguous, every byte loaded is used, and the loop vectorises. For memory-bound loops the speed-up is roughly the ratio of bytes loaded per useful byte.
:::

**3.** What problem does keeping an invariant (such as "rationals are always in lowest terms") solve, and how does Fortran help enforce it?

:::answer Answer
An invariant lets every operation assume a canonical form, which makes operations simpler (equality is component-wise) and results consistent. To enforce it, all values must be created through a constructor that establishes it, and nothing outside the module should be able to break it. Fortran helps with `private` components (`integer, private :: num, den`), which prevent other code from writing `q%den = 0`; then the only way to make a value is through the module's public procedures. (The exercise keeps the components public so the tests can inspect them.)
:::

## Module project: a charged particle in electromagnetic fields

**Goal.** Using the `vec3` type of section 9.6, simulate a charged particle in uniform fields **E** and **B** with the **Boris pusher**, the standard algorithm of plasma particle-in-cell codes. Check that:

- with **E** = 0, the particle gyrates on a circle with the cyclotron frequency ω = qB/m, and its speed is conserved to round-off;
- with **E** ⊥ **B**, the guiding centre drifts with the **E×B** velocity **E**×**B**/B², independent of charge and mass.

:::answer Full solution with line-by-line explanation
```fortran
module vec3_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, vec3, operator(+), operator(-), operator(*), operator(/), operator(.dot.), operator(.cross.), norm

    type :: vec3
        real(dp) :: x = 0.0_dp, y = 0.0_dp, z = 0.0_dp
    end type vec3

    interface operator(+)
        module procedure add
    end interface
    interface operator(-)
        module procedure sub
    end interface
    interface operator(*)
        module procedure scale_left, scale_right
    end interface
    interface operator(/)
        module procedure divide
    end interface
    interface operator(.dot.)
        module procedure dot
    end interface
    interface operator(.cross.)
        module procedure cross
    end interface

contains
    elemental type(vec3) function add(a, b)
        type(vec3), intent(in) :: a, b
        add = vec3(a%x + b%x, a%y + b%y, a%z + b%z)
    end function add
    elemental type(vec3) function sub(a, b)
        type(vec3), intent(in) :: a, b
        sub = vec3(a%x - b%x, a%y - b%y, a%z - b%z)
    end function sub
    elemental type(vec3) function scale_left(s, a)
        real(dp), intent(in) :: s
        type(vec3), intent(in) :: a
        scale_left = vec3(s * a%x, s * a%y, s * a%z)
    end function scale_left
    elemental type(vec3) function scale_right(a, s)
        type(vec3), intent(in) :: a
        real(dp), intent(in) :: s
        scale_right = vec3(s * a%x, s * a%y, s * a%z)
    end function scale_right
    elemental type(vec3) function divide(a, s)
        type(vec3), intent(in) :: a
        real(dp), intent(in) :: s
        divide = vec3(a%x / s, a%y / s, a%z / s)
    end function divide
    elemental real(dp) function dot(a, b)
        type(vec3), intent(in) :: a, b
        dot = a%x * b%x + a%y * b%y + a%z * b%z
    end function dot
    elemental type(vec3) function cross(a, b)
        type(vec3), intent(in) :: a, b
        cross = vec3(a%y * b%z - a%z * b%y, a%z * b%x - a%x * b%z, a%x * b%y - a%y * b%x)
    end function cross
    elemental real(dp) function norm(a)
        type(vec3), intent(in) :: a
        norm = sqrt(dot(a, a))
    end function norm
end module vec3_mod

module boris
    use vec3_mod
    implicit none
    private
    public :: charged_t, boris_step

    type :: charged_t
        real(dp) :: q = 1.0_dp, m = 1.0_dp
        type(vec3) :: r, v
    end type charged_t

contains
    !> One Boris step: half electric kick, magnetic rotation, half electric kick, drift.
    subroutine boris_step(p, e, b, dt)
        type(charged_t), intent(inout) :: p
        type(vec3), intent(in) :: e, b
        real(dp), intent(in) :: dt
        type(vec3) :: v_minus, v_prime, v_plus, t, s
        real(dp) :: qmdt2

        qmdt2 = p%q * dt / (2.0_dp * p%m)
        v_minus = p%v + qmdt2 * e                          ! first half of the electric impulse
        t = qmdt2 * b                                      ! rotation vector, |t| = tan(theta/2) to 2nd order
        s = (2.0_dp / (1.0_dp + (t .dot. t))) * t
        v_prime = v_minus + (v_minus .cross. t)
        v_plus = v_minus + (v_prime .cross. s)             ! exact rotation: |v_plus| = |v_minus|
        p%v = v_plus + qmdt2 * e                           ! second half of the electric impulse
        p%r = p%r + dt * p%v                               ! leapfrog drift
    end subroutine boris_step
end module boris

program gyration
    use vec3_mod
    use boris
    implicit none
    type(charged_t) :: p
    type(vec3) :: e, b, r_start, centre_sum, drift
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: dt, period, speed0, max_speed_error, x_max, x_min
    integer :: step, n_steps, n_orbits

    ! --- Test 1: pure magnetic field, B = 1 along z, q = m = 1: cyclotron frequency 1
    b = vec3(0.0_dp, 0.0_dp, 1.0_dp)
    e = vec3()
    p%r = vec3(1.0_dp, 0.0_dp, 0.0_dp)
    p%v = vec3(0.0_dp, 1.0_dp, 0.5_dp)                 ! includes motion along B: a helix
    period = 2.0_dp * pi                                ! 2 pi m / (q B)
    n_steps = 200
    dt = period / n_steps
    speed0 = norm(p%v)
    max_speed_error = 0.0_dp
    x_max = -huge(1.0_dp)
    x_min = huge(1.0_dp)
    do step = 1, n_steps
        call boris_step(p, e, b, dt)
        max_speed_error = max(max_speed_error, abs(norm(p%v) - speed0))
        x_max = max(x_max, p%r%x)
        x_min = min(x_min, p%r%x)
    end do
    print '(a)', 'Test 1: gyration in B = z'
    print '(a, es10.2)', '  max |speed - speed0|           : ', max_speed_error
    print '(a, f8.5, a)', '  orbit diameter in x            : ', x_max - x_min, '  (2 r_L = 2)'
    print '(a, 3f9.5)', '  position after one period      : ', p%r
    print '(a, f9.5)', '  distance moved along B (0.5 T) : ', p%r%z

    ! --- Test 2: E along y, B along z: E x B drift along +x with speed E/B = 0.1
    e = vec3(0.0_dp, 0.1_dp, 0.0_dp)
    n_orbits = 20
    do step = 1, 2                                         ! same drift for opposite charges
        p%q = merge(1.0_dp, -1.0_dp, step == 1)
        p%m = merge(1.0_dp, 0.25_dp, step == 1)
        p%r = vec3()
        p%v = vec3(0.0_dp, 0.0_dp, 0.0_dp)
        period = 2.0_dp * pi * p%m / abs(p%q)
        dt = period / n_steps
        r_start = p%r
        centre_sum = vec3()
        block
            integer :: k
            do k = 1, n_orbits * n_steps
                call boris_step(p, e, b, dt)
                centre_sum = centre_sum + p%r
            end do
        end block
        drift = (p%r - r_start) / (n_orbits * period)
        print '(/, a, f5.1, a, f5.2)', 'Test 2: E x B drift, q = ', p%q, ', m = ', p%m
        print '(a, 3f10.6)', '  measured drift velocity : ', drift
        print '(a, 3f10.6)', '  E x B / B^2             : ', (e .cross. b) / (b .dot. b)
    end do
end program gyration
```

**The vector type.** This version uses standalone generic interfaces (`interface operator(+)`), which work for both argument orders without the `class` passed-object rules, and adds `/` by a scalar. All operations are `elemental`, so arrays of `vec3` work too.

**The Boris pusher.** The Lorentz force **F** = q(**E** + **v**×**B**) is split into two half electric kicks around a pure magnetic **rotation**. The rotation is built so that |**v**⁺| = |**v**⁻| exactly (it's a rotation by an angle θ with tan(θ/2) = qBΔt/2m), so in a pure magnetic field the speed, and the kinetic energy, are conserved to round-off for any time step. That property, plus long-term stability, is why the Boris scheme has been the workhorse of plasma simulation for over 50 years.

**Test 1.** With q = m = B = 1, the gyration period is 2π and the Larmor radius is v⊥/ω = 1, so the orbit diameter is 2. The speed error is at round-off level (~10⁻¹⁵). After one period the particle is back near (1, 0) in x, y (a slight phase error of order Δt² remains) and has moved 0.5 × 2π ≈ 3.14 along **B**, because v∥ = 0.5 is unaffected by the magnetic force.

**Test 2.** A particle starting at rest in crossed fields moves on a cycloid; averaged over whole gyration periods, its displacement gives the drift velocity, which matches **E**×**B**/B² = (0.1, 0, 0). The second run, with negative charge and a quarter of the mass, gyrates the other way four times as fast but drifts with the same velocity, as theory predicts. Changing `n_orbits` shows the measured drift converging.

**Extensions.** Add a gradient in B and measure the ∇B drift; plot the trajectory by writing positions to a file; compare against an explicit Runge–Kutta integrator over many orbits and watch RK4's energy drift while Boris stays bounded.
:::
