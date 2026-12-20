---
title: Object-Oriented Fortran
part: Part II · Modern Fortran
focus: ★★☆ Important
time: 8 h
summary: Encapsulation with private components and constructors; type extension (inheritance) with extends; polymorphic variables with class(…), dynamic dispatch and overriding; abstract types and deferred bindings as interfaces; select type to recover the dynamic type; unlimited polymorphism class(*); allocate with mold and source; final procedures; when object orientation helps numerical code and when it gets in the way. Project: a pluggable ODE-integrator framework where Euler, RK4 and velocity Verlet are interchangeable objects driving any physical system.
---

Fortran 2003 added full support for object-oriented programming: encapsulation, inheritance, polymorphism and dynamic dispatch. In numerical code, these are most useful at the level of **design**: making methods, models and boundary conditions interchangeable behind a common interface, while the inner loops stay plain arrays. This module shows the features and where to use them.

## 10.1 Encapsulation: private components and constructors

A type with `private` components can only be created and changed through its module's procedures, so it can maintain **invariants**. A generic interface with the same name as the type acts as a **custom constructor**:

```fortran
module temperature_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: temperature_t

    type :: temperature_t
        private
        real(dp) :: kelvin = 0.0_dp                ! invariant: never negative
    contains
        procedure :: in_celsius, in_fahrenheit
    end type temperature_t

    interface temperature_t                        ! a constructor with the type's name
        module procedure from_value
    end interface

contains
    function from_value(value, unit) result(t)
        real(dp), intent(in) :: value
        character(len=*), intent(in) :: unit
        type(temperature_t) :: t
        select case (unit)
        case ('K')
            t%kelvin = value
        case ('C')
            t%kelvin = value + 273.15_dp
        case ('F')
            t%kelvin = (value - 32.0_dp) * 5.0_dp / 9.0_dp + 273.15_dp
        case default
            error stop 'temperature_t: unknown unit ' // unit
        end select
        if (t%kelvin < 0.0_dp) error stop 'temperature_t: below absolute zero'
    end function from_value

    pure real(dp) function in_celsius(self)
        class(temperature_t), intent(in) :: self
        in_celsius = self%kelvin - 273.15_dp
    end function in_celsius

    pure real(dp) function in_fahrenheit(self)
        class(temperature_t), intent(in) :: self
        in_fahrenheit = (self%kelvin - 273.15_dp) * 9.0_dp / 5.0_dp + 32.0_dp
    end function in_fahrenheit
end module temperature_mod

program encapsulation
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use temperature_mod
    implicit none
    type(temperature_t) :: body
    body = temperature_t(98.6_dp, 'F')
    print '(a, f6.2, a)', 'body temperature: ', body%in_celsius(), ' C'
    ! body%kelvin = -5.0_dp      ! compile-time error: kelvin is private
end program encapsulation
```

## 10.2 Inheritance and polymorphism

`type, extends(parent) :: child` creates a type that has all the parent's components and bindings, plus its own. A child can **override** a parent's binding. A variable declared `class(parent)` is **polymorphic**: it may hold a parent or any extension, and calls to its bindings are dispatched at run time to the version of its **dynamic type**:

```fortran
module shapes
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, shape_t, circle_t, rectangle_t, square_t

    type, abstract :: shape_t                          ! abstract: no object of this type can exist
        character(len=12) :: label = ''
    contains
        procedure(area_iface), deferred :: area        ! every extension must provide area
        procedure :: describe                          ! inherited as is
    end type shape_t

    abstract interface
        pure real(dp) function area_iface(self)
            import :: shape_t, dp
            class(shape_t), intent(in) :: self
        end function area_iface
    end interface

    type, extends(shape_t) :: circle_t
        real(dp) :: radius = 1.0_dp
    contains
        procedure :: area => circle_area
    end type circle_t

    type, extends(shape_t) :: rectangle_t
        real(dp) :: width = 1.0_dp, height = 1.0_dp
    contains
        procedure :: area => rectangle_area
    end type rectangle_t

    type, extends(rectangle_t) :: square_t             ! a square is a rectangle: inherits its area
    end type square_t

contains
    subroutine describe(self)
        class(shape_t), intent(in) :: self
        print '(a12, a, f9.4)', self%label, ' area = ', self%area()   ! dispatched at run time
    end subroutine describe

    pure real(dp) function circle_area(self)
        class(circle_t), intent(in) :: self
        circle_area = acos(-1.0_dp) * self%radius**2
    end function circle_area

    pure real(dp) function rectangle_area(self)
        class(rectangle_t), intent(in) :: self
        rectangle_area = self%width * self%height
    end function rectangle_area
end module shapes

module shape_list
    use shapes
    implicit none
    type :: shape_box                                  ! a wrapper: Fortran has no arrays of class(...) with mixed types
        class(shape_t), allocatable :: s
    end type shape_box
end module shape_list

program polymorphism
    use shapes
    use shape_list
    implicit none
    type(shape_box) :: shapes_(3)
    integer :: i
    real(dp) :: total

    allocate (shapes_(1)%s, source=circle_t(label='circle', radius=1.0_dp))
    allocate (shapes_(2)%s, source=rectangle_t(label='rectangle', width=2.0_dp, height=3.0_dp))
    allocate (shapes_(3)%s, source=square_t(label='square', width=1.5_dp, height=1.5_dp))

    total = 0.0_dp
    do i = 1, size(shapes_)
        call shapes_(i)%s%describe()
        total = total + shapes_(i)%s%area()
    end do
    print '(a, f9.4)', 'total area = ', total
end program polymorphism
```

- An **abstract type** with **deferred** bindings is an interface: it says *what* every extension can do without saying *how*. `class(shape_t)` variables can hold any concrete extension.
- In an extension, `procedure :: area => circle_area` provides or overrides the binding; the passed-object dummy is declared `class(circle_t)`.
- An array element of `class(shape_t)` must have one dynamic type for the whole array, so a heterogeneous collection uses a wrapper type with an allocatable polymorphic component (`shape_box`).
- `allocate (shapes_(1)%s, source=circle_t(…))` gives the component the dynamic type and value of the constructor. Fortran 2008 also allows **polymorphic assignment**, `shapes_(1)%s = circle_t(…)`, which (re)allocates the left side automatically; it is fine for simple variables (the exercise below uses it), but some compiler versions, gfortran 13 included, crash on it for components of array elements, so `allocate (…, source=…)` is the portable form.

:::quiz single
`class(shape_t), allocatable :: s` and `s = square_t(width=2.0_dp, height=2.0_dp)`. Which function runs when you call `s%area()`?
- [ ] An error, because `shape_t` has no implementation of `area`
- [ ] `shape_t`'s deferred binding
- [x] `rectangle_area`, inherited by `square_t` from `rectangle_t`
- [ ] Whichever was compiled last
> Dispatch uses the dynamic type, `square_t`, which inherits the `area` binding of `rectangle_t` because it doesn't override it.
:::

:::mem A polymorphic allocatable carries its dynamic type
```fortran
class(shape_t), allocatable :: s
allocate (s, source=circle_t(label='c', radius=2.0_dp))
deallocate (s)
allocate (s, source=rectangle_t(label='r', width=1.0_dp, height=3.0_dp))
```
@ 1 | Declared type shape_t, not allocated: no dynamic type yet
stack main
  s : class(shape_t) -> NULL
@ 2 | The descriptor records the dynamic type circle_t; s%area() dispatches to circle_area
stack main
  s : class(shape_t) -> #o1 *
heap
  #o1 : circle_t = label='c' | radius=2.0 *
@ 3 | Deallocated
stack main
  s : class(shape_t) -> NULL *
heap
  #o1 (freed) : circle_t = label='c' | radius=2.0
@ 4 | The same variable now holds a rectangle_t: same declared type, new dynamic type
stack main
  s : class(shape_t) -> #o2 *
heap
  #o1 (freed) : circle_t = label='c' | radius=2.0
  #o2 : rectangle_t = label='r' | width=1.0 | height=3.0 *
:::

## 10.3 select type

Sometimes you must know the actual type behind a polymorphic variable, for example to access a component that only one extension has. `select type` branches on the dynamic type:

```fortran norun
select type (sh => shapes_(i)%s)
type is (circle_t)                 ! exactly this type: sh is a type(circle_t) inside the block
    print *, 'radius', sh%radius
class is (rectangle_t)             ! this type or any extension of it (includes square_t)
    print *, 'aspect ratio', sh%width / sh%height
class default
    print *, 'some other shape'
end select
```

Frequent `select type` is a design smell: it puts knowledge of all extensions in one place, which is what dynamic dispatch is meant to avoid. Prefer a deferred binding when possible; `select type` is unavoidable for **unlimited polymorphic** values.

:::quiz multi
`type, extends(shape_t) :: circle_t` and a subroutine with dummy argument `class(shape_t), intent(in) :: s`. Which statements are true?
- [x] The subroutine can be called with a `type(circle_t)` actual argument
- [x] `s%area()` calls the `area` binding of the actual argument's dynamic type
- [ ] Inside the subroutine, `s%radius` is accessible directly
- [ ] A dummy declared `type(shape_t)` would also accept a `circle_t`
- [x] `select type` can recover the `circle_t` to reach its components
> Only components of the declared type are visible through `class(shape_t)`; `select type` is needed for `radius`. A `type(shape_t)` dummy is not polymorphic and accepts only `shape_t` itself (and an abstract type can't be used that way at all).
:::

## 10.4 Unlimited polymorphism: class(*)

`class(*)` can hold a value of **any** type, intrinsic or derived. It's how generic containers (a list or dictionary of arbitrary values) are written, at the cost of a `select type` to get the value back:

```fortran
program anything
    implicit none
    class(*), allocatable :: items(:)
    class(*), allocatable :: x
    integer :: i

    allocate (items(3), source=[1, 2, 3])                ! all elements share one dynamic type: integer
    x = 3.5                                              ! now a real
    call show(x)
    x = 'a string'                                       ! now a character
    call show(x)
    do i = 1, size(items)
        call show(items(i))
    end do
contains
    subroutine show(v)
        class(*), intent(in) :: v
        select type (v)
        type is (integer)
            print '(a, i0)', 'integer   ', v
        type is (real)
            print '(a, f0.2)', 'real      ', v
        type is (character(len=*))
            print '(2a)', 'character ', v
        class default
            print '(a)', 'something else'
        end select
    end subroutine show
end program anything
```

## 10.5 allocate with mold and source, and finalisation

- `allocate (b, source=a)` allocates `b` with the dynamic type **and value** of `a` (a deep "clone"); `allocate (b, mold=a)` gives `b` the dynamic type and shape of `a` without copying values. Both work for polymorphic variables, which is how you copy an object whose type you don't know.
- A **final procedure** (`final :: cleanup`) runs automatically when an object is deallocated or goes out of scope. With allocatable components you rarely need one; finalisers matter for releasing external resources (C memory, files, GPU buffers, MPI communicators). The rules about exactly when finalisers run on function results and assignments are intricate and compilers differ; don't rely on finalisers for anything subtle.

## 10.6 Object orientation in numerical code

Use objects for **architecture**, arrays for **arithmetic**:

- **Good uses**: interchangeable algorithms (integrators, solvers, preconditioners), physical models (potentials, equations of state, boundary conditions), I/O back-ends. A driver works with `class(integrator_t)` and the user chooses an implementation at run time.
- **Avoid**: a polymorphic object per grid point or particle with a binding called in the innermost loop. Each dynamic call blocks inlining and vectorisation. Give the polymorphic object methods that operate on **whole arrays**, so the dispatch cost is paid once per step, not once per element.
- **Keep hierarchies shallow.** One abstract interface and several concrete implementations covers most needs; deep inheritance trees are hard to follow.

:::exercise Interchangeable potentials
In a module `potentials`, define an abstract type `potential_t` with a deferred binding `energy(self, r)` (pure, `real(dp)`, r is a distance) and a non-deferred binding `force(self, r)` that computes −dV/dr by the central difference [V(r+h) − V(r−h)]/(2h) with h = 1e-6·max(r, 1). Then implement two extensions:

- `lennard_jones_t` with components `epsilon` and `sigma`: V = 4ε[(σ/r)¹² − (σ/r)⁶];
- `harmonic_t` with components `k` and `r0`: V = ½k(r − r₀)².

```fortran starter
module potentials
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, potential_t, lennard_jones_t, harmonic_t

    type, abstract :: potential_t
    end type potential_t

    type, extends(potential_t) :: lennard_jones_t
        real(dp) :: epsilon = 1.0_dp, sigma = 1.0_dp
    end type lennard_jones_t

    type, extends(potential_t) :: harmonic_t
        real(dp) :: k = 1.0_dp, r0 = 1.0_dp
    end type harmonic_t
end module potentials
```

```fortran solution
module potentials
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, potential_t, lennard_jones_t, harmonic_t

    type, abstract :: potential_t
    contains
        procedure(energy_iface), deferred :: energy
        procedure :: force
    end type potential_t

    abstract interface
        pure real(dp) function energy_iface(self, r)
            import :: potential_t, dp
            class(potential_t), intent(in) :: self
            real(dp), intent(in) :: r
        end function energy_iface
    end interface

    type, extends(potential_t) :: lennard_jones_t
        real(dp) :: epsilon = 1.0_dp, sigma = 1.0_dp
    contains
        procedure :: energy => lj_energy
    end type lennard_jones_t

    type, extends(potential_t) :: harmonic_t
        real(dp) :: k = 1.0_dp, r0 = 1.0_dp
    contains
        procedure :: energy => harmonic_energy
    end type harmonic_t

contains
    pure real(dp) function force(self, r)
        class(potential_t), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp) :: h
        h = 1.0e-6_dp * max(r, 1.0_dp)
        force = -(self%energy(r + h) - self%energy(r - h)) / (2.0_dp * h)
    end function force

    pure real(dp) function lj_energy(self, r)
        class(lennard_jones_t), intent(in) :: self
        real(dp), intent(in) :: r
        real(dp) :: sr6
        sr6 = (self%sigma / r)**6
        lj_energy = 4.0_dp * self%epsilon * (sr6**2 - sr6)
    end function lj_energy

    pure real(dp) function harmonic_energy(self, r)
        class(harmonic_t), intent(in) :: self
        real(dp), intent(in) :: r
        harmonic_energy = 0.5_dp * self%k * (r - self%r0)**2
    end function harmonic_energy
end module potentials
```

```fortran tests
program test_potentials
    use potentials
    use check_mod
    implicit none
    class(potential_t), allocatable :: v
    real(dp) :: rmin
    v = lennard_jones_t(epsilon=2.0_dp, sigma=1.0_dp)
    rmin = 2.0_dp**(1.0_dp / 6.0_dp)
    call check_close('LJ energy at sigma is 0', v%energy(1.0_dp), 0.0_dp, 1.0e-12_dp)
    call check_close('LJ minimum depth is -epsilon', v%energy(rmin), -2.0_dp, 1.0e-12_dp)
    call check_close('LJ force vanishes at minimum', v%force(rmin), 0.0_dp, 1.0e-6_dp)
    call check('LJ is repulsive at r = 0.95', v%force(0.95_dp) > 0.0_dp)
    v = harmonic_t(k=3.0_dp, r0=1.5_dp)
    call check_close('harmonic energy', v%energy(2.5_dp), 1.5_dp, 1.0e-12_dp)
    call check_close('harmonic force = -k(r - r0)', v%force(2.5_dp), -3.0_dp, 1.0e-6_dp)
    call check_done()
end program test_potentials
```

**Line by line.** The abstract type declares one deferred binding, `energy`, with an abstract interface, and one ordinary binding, `force`, which is written **once** in terms of `energy` and inherited by every potential: the template-method pattern. Inside `force`, `self%energy(…)` dispatches to whichever concrete potential `self` is. Each extension only provides its energy. The test holds both potentials in the same `class(potential_t), allocatable` variable, reassigned with polymorphic assignment. The LJ minimum is at r = 2^(1/6)σ with depth −ε, and the force there vanishes to within the finite-difference error.
:::

:::exercise A queue that holds anything
In a module `queues`, write a first-in-first-out queue of **arbitrary values**. Use a wrapper type `item_t` with a `class(*), allocatable :: value` component, and a type `queue_t` with an allocatable array of `item_t` and integer `head` and `count` components. Bindings:

- `push(self, x)`: append a value of any type (grow the array by doubling when full; store with `allocate (…, source=x)`);
- `pop(self, x)`: remove the oldest value into `class(*), allocatable, intent(out) :: x`;
- `size_of(self)`: number of stored values.

Keep it simple: when popping, advance `head`; when growing, copy the live items to the start of the new array.

```fortran starter
module queues
    implicit none
    private
    public :: queue_t

    type :: item_t
        class(*), allocatable :: value
    end type item_t

    type :: queue_t
        type(item_t), allocatable :: items(:)
        integer :: head = 1, count = 0
    contains
        procedure :: push, pop, size_of
    end type queue_t

contains
    subroutine push(self, x)
        class(queue_t), intent(inout) :: self
        class(*), intent(in) :: x
        select type (x)
        type is (integer)
            self%count = self%count + 1
        end select
    end subroutine push

    subroutine pop(self, x)
        class(queue_t), intent(inout) :: self
        class(*), allocatable, intent(out) :: x
        allocate (x, source=self%count)
    end subroutine pop

    integer function size_of(self)
        class(queue_t), intent(in) :: self
        size_of = self%count
    end function size_of
end module queues
```

```fortran solution
module queues
    implicit none
    private
    public :: queue_t

    type :: item_t
        class(*), allocatable :: value
    end type item_t

    type :: queue_t
        type(item_t), allocatable :: items(:)
        integer :: head = 1, count = 0
    contains
        procedure :: push, pop, size_of
    end type queue_t

contains
    subroutine push(self, x)
        class(queue_t), intent(inout) :: self
        class(*), intent(in) :: x
        type(item_t), allocatable :: bigger(:)
        integer :: i, tail
        if (.not. allocated(self%items)) allocate (self%items(4))
        tail = self%head + self%count                       ! next free slot
        if (tail > size(self%items)) then                   ! full: compact into a bigger array
            allocate (bigger(max(4, 2 * self%count)))
            do i = 1, self%count
                call copy_out(self%items(self%head + i - 1)%value, bigger(i)%value)
            end do
            call move_alloc(bigger, self%items)
            self%head = 1
            tail = self%count + 1
        end if
        call copy_out(x, self%items(tail)%value)
        self%count = self%count + 1
    end subroutine push

    subroutine pop(self, x)
        class(queue_t), intent(inout) :: self
        class(*), allocatable, intent(out) :: x
        if (self%count == 0) error stop 'pop: queue is empty'
        call copy_out(self%items(self%head)%value, x)
        deallocate (self%items(self%head)%value)
        self%head = self%head + 1
        self%count = self%count - 1
    end subroutine pop

    subroutine copy_out(stored, x)
        class(*), intent(in) :: stored
        class(*), allocatable, intent(out) :: x
        allocate (x, source=stored)
    end subroutine copy_out

    integer function size_of(self)
        class(queue_t), intent(in) :: self
        size_of = self%count
    end function size_of
end module queues
```

```fortran tests
program test_queues
    use queues
    use check_mod
    implicit none
    type(queue_t) :: q
    class(*), allocatable :: v
    integer :: i, total
    call q%push(7)
    call q%push('seven')
    call q%push(7.5)
    call check_eq('three items', q%size_of(), 3)
    call q%pop(v)
    select type (v)
    type is (integer)
        call check_eq('first out is the integer 7', v, 7)
    class default
        call check('first out is an integer', .false.)
    end select
    call q%pop(v)
    select type (v)
    type is (character(len=*))
        call check_eq('second out is the string', v, 'seven')
    class default
        call check('second out is a string', .false.)
    end select
    do i = 1, 20                                ! force several reallocations
        call q%push(i)
    end do
    call q%pop(v)                               ! the real 7.5
    call check_eq('21 items before draining', q%size_of(), 20)
    total = 0
    do while (q%size_of() > 0)
        call q%pop(v)
        select type (v)
        type is (integer)
            total = total + v
        end select
    end do
    call check_eq('sum of 1..20 in FIFO order', total, 210)
    call check_done()
end program test_queues
```

**Line by line.** Each slot is an `item_t` whose `value` can hold any type. All copies go through one small helper, `copy_out`, which does `allocate (x, source=stored)`: the new value gets the dynamic type, length and value of the stored one. `pop` copies the oldest value to the caller and frees its slot. When the tail reaches the end of the array, `push` copies the live items to the front of a new array, which also reclaims the slots freed by earlier pops, and `move_alloc(bigger, self%items)` swaps the arrays in without a further copy.

**Why a helper?** Writing `allocate (…, source=self%items(k)%value)` directly is legal, but unlimited polymorphic components are an area where compilers still have bugs: gfortran 13 mis-handles exactly that pattern (a crash, or a character value whose length is lost after `move_alloc`). Passing the component to a procedure with a plain `class(*)` dummy argument sidesteps it. When a correct program crashes inside compiler-generated code, isolating the construct in a tiny helper and trying again is a useful technique. The caller recovers the value with `select type`; `type is (character(len=*))` matches a string of any length.
:::

## Challenge questions

**1.** Why does a heterogeneous collection of shapes need a wrapper type, instead of `class(shape_t), allocatable :: shapes(:)`?

:::answer Answer
A polymorphic array has a single dynamic type shared by all its elements: `allocate (circle_t :: shapes(3))` makes three circles. To mix circles and rectangles, each element must have its own dynamic type, which requires each element to be a separate polymorphic object. The wrapper `type :: shape_box; class(shape_t), allocatable :: s; end type` gives every array element its own allocatable polymorphic component.
:::

**2.** A code defines `type, abstract :: cell_t` with a deferred `update` binding and stores a million `cell_box` objects, calling `cells(i)%c%update()` in the time loop. Why is this slow, and how would you restructure it?

:::answer Answer
Each call is an indirect (virtual) call through a type descriptor: the compiler can't inline it, can't vectorise the loop, and each cell is a separate heap allocation scattered in memory, which destroys cache locality. Restructure so that polymorphism acts on collections: one object per *kind* of cell, each holding contiguous arrays of its cells' data, with an `update_all` binding that loops over its arrays internally. Dispatch then happens a handful of times per step, and the inner loops are plain, vectorisable array code.
:::

**3.** What's the difference between `type is (rectangle_t)` and `class is (rectangle_t)` in `select type`?

:::answer Answer
`type is` matches only if the dynamic type is exactly `rectangle_t`. `class is` matches `rectangle_t` and any of its extensions (here, `square_t`), and inside the block the associate name is polymorphic `class(rectangle_t)`. If several `class is` guards match, the most specific one (the deepest extension) is chosen; a matching `type is` guard always takes precedence.
:::

## Module project: a pluggable ODE-integrator framework

**Goal.** Write an abstract `system_t` (a physical system with state y and derivative f(t, y)) and an abstract `integrator_t` with a deferred `step` binding. Implement:

- systems: a harmonic oscillator and a pendulum (both written as y = [q, p]);
- integrators: explicit Euler, classical RK4 and velocity Verlet (which needs the system to provide accelerations, so it works through a further abstract type `mechanical_t`);
- a driver that runs every integrator on every system for many periods and reports the **energy drift**, showing that symplectic Verlet keeps energy bounded while RK4's error grows steadily and Euler's explodes.

:::answer Full solution with line-by-line explanation
```fortran
module ode_framework
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, system_t, mechanical_t, integrator_t, euler_t, rk4_t, verlet_t

    !------------------------------------------------------------ systems
    type, abstract :: system_t
    contains
        procedure(rhs_iface), deferred :: rhs          ! dy/dt = f(t, y)
        procedure(energy_iface), deferred :: energy
    end type system_t

    abstract interface
        pure function rhs_iface(self, t, y) result(dydt)
            import :: system_t, dp
            class(system_t), intent(in) :: self
            real(dp), intent(in) :: t, y(:)
            real(dp) :: dydt(size(y))
        end function rhs_iface
        pure real(dp) function energy_iface(self, y)
            import :: system_t, dp
            class(system_t), intent(in) :: self
            real(dp), intent(in) :: y(:)
        end function energy_iface
    end interface

    !> A Hamiltonian system with y = [q, p], H = p^2/2 + V(q): rhs is defined once from accel.
    type, abstract, extends(system_t) :: mechanical_t
    contains
        procedure(accel_iface), deferred :: accel      ! d^2q/dt^2 = a(q)
        procedure :: rhs => mechanical_rhs
    end type mechanical_t

    abstract interface
        pure function accel_iface(self, q) result(a)
            import :: mechanical_t, dp
            class(mechanical_t), intent(in) :: self
            real(dp), intent(in) :: q(:)
            real(dp) :: a(size(q))
        end function accel_iface
    end interface

    !------------------------------------------------------------ integrators
    type, abstract :: integrator_t
        character(len=16) :: name = ''
    contains
        procedure(step_iface), deferred :: step
    end type integrator_t

    abstract interface
        subroutine step_iface(self, sys, t, y, dt)
            import :: integrator_t, system_t, dp
            class(integrator_t), intent(in) :: self
            class(system_t), intent(in) :: sys
            real(dp), intent(inout) :: t, y(:)
            real(dp), intent(in) :: dt
        end subroutine step_iface
    end interface

    type, extends(integrator_t) :: euler_t
    contains
        procedure :: step => euler_step
    end type euler_t

    type, extends(integrator_t) :: rk4_t
    contains
        procedure :: step => rk4_step
    end type rk4_t

    type, extends(integrator_t) :: verlet_t
    contains
        procedure :: step => verlet_step
    end type verlet_t

contains

    pure function mechanical_rhs(self, t, y) result(dydt)
        class(mechanical_t), intent(in) :: self
        real(dp), intent(in) :: t, y(:)
        real(dp) :: dydt(size(y))
        integer :: n
        n = size(y) / 2
        dydt(1:n) = y(n + 1:)                      ! dq/dt = p (unit mass)
        dydt(n + 1:) = self%accel(y(1:n))          ! dp/dt = a(q)
        if (.false.) dydt(1) = dydt(1) + t         ! t unused for autonomous systems
    end function mechanical_rhs

    subroutine euler_step(self, sys, t, y, dt)
        class(euler_t), intent(in) :: self
        class(system_t), intent(in) :: sys
        real(dp), intent(inout) :: t, y(:)
        real(dp), intent(in) :: dt
        y = y + dt * sys%rhs(t, y)
        t = t + dt
        if (.false.) print *, self%name
    end subroutine euler_step

    subroutine rk4_step(self, sys, t, y, dt)
        class(rk4_t), intent(in) :: self
        class(system_t), intent(in) :: sys
        real(dp), intent(inout) :: t, y(:)
        real(dp), intent(in) :: dt
        real(dp), dimension(size(y)) :: k1, k2, k3, k4
        k1 = sys%rhs(t, y)
        k2 = sys%rhs(t + dt / 2, y + dt / 2 * k1)
        k3 = sys%rhs(t + dt / 2, y + dt / 2 * k2)
        k4 = sys%rhs(t + dt, y + dt * k3)
        y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t = t + dt
        if (.false.) print *, self%name
    end subroutine rk4_step

    subroutine verlet_step(self, sys, t, y, dt)
        class(verlet_t), intent(in) :: self
        class(system_t), intent(in) :: sys
        real(dp), intent(inout) :: t, y(:)
        real(dp), intent(in) :: dt
        integer :: n
        n = size(y) / 2
        select type (sys)
        class is (mechanical_t)                    ! Verlet needs the q/p structure
            y(n + 1:) = y(n + 1:) + dt / 2 * sys%accel(y(1:n))     ! half kick
            y(1:n) = y(1:n) + dt * y(n + 1:)                        ! drift
            y(n + 1:) = y(n + 1:) + dt / 2 * sys%accel(y(1:n))     ! half kick
        class default
            error stop 'verlet: system is not a mechanical_t'
        end select
        t = t + dt
        if (.false.) print *, self%name
    end subroutine verlet_step

end module ode_framework

module example_systems
    use ode_framework
    implicit none
    private
    public :: oscillator_t, pendulum_t

    type, extends(mechanical_t) :: oscillator_t
        real(dp) :: omega = 1.0_dp
    contains
        procedure :: accel => osc_accel
        procedure :: energy => osc_energy
    end type oscillator_t

    type, extends(mechanical_t) :: pendulum_t
        real(dp) :: g_over_l = 1.0_dp
    contains
        procedure :: accel => pend_accel
        procedure :: energy => pend_energy
    end type pendulum_t

contains
    pure function osc_accel(self, q) result(a)
        class(oscillator_t), intent(in) :: self
        real(dp), intent(in) :: q(:)
        real(dp) :: a(size(q))
        a = -self%omega**2 * q
    end function osc_accel

    pure real(dp) function osc_energy(self, y)
        class(oscillator_t), intent(in) :: self
        real(dp), intent(in) :: y(:)
        osc_energy = 0.5_dp * y(2)**2 + 0.5_dp * self%omega**2 * y(1)**2
    end function osc_energy

    pure function pend_accel(self, q) result(a)
        class(pendulum_t), intent(in) :: self
        real(dp), intent(in) :: q(:)
        real(dp) :: a(size(q))
        a = -self%g_over_l * sin(q)
    end function pend_accel

    pure real(dp) function pend_energy(self, y)
        class(pendulum_t), intent(in) :: self
        real(dp), intent(in) :: y(:)
        pend_energy = 0.5_dp * y(2)**2 + self%g_over_l * (1.0_dp - cos(y(1)))
    end function pend_energy
end module example_systems

program compare_integrators
    use ode_framework
    use example_systems
    implicit none

    type :: integrator_box
        class(integrator_t), allocatable :: m
    end type
    type :: system_box
        class(mechanical_t), allocatable :: s
        character(len=12) :: label
    end type

    type(integrator_box) :: methods(3)
    type(system_box) :: systems(2)
    real(dp), parameter :: dt = 0.05_dp
    integer, parameter :: n_steps = 20000           ! about 160 oscillation periods
    real(dp) :: t, y(2), e0, worst, e_mid
    integer :: i, j, k

    allocate (methods(1)%m, source=euler_t(name='Euler'))
    allocate (methods(2)%m, source=rk4_t(name='RK4'))
    allocate (methods(3)%m, source=verlet_t(name='Verlet'))
    allocate (systems(1)%s, source=oscillator_t(omega=1.0_dp))
    systems(1)%label = 'oscillator'
    allocate (systems(2)%s, source=pendulum_t(g_over_l=1.0_dp))
    systems(2)%label = 'pendulum'

    print '(a, f5.3, a, i0, a)', 'dt = ', dt, ', ', n_steps, ' steps; relative energy error:'
    print '(a)', 'system       method      at mid-run     at end         max over run'
    do j = 1, size(systems)
        do i = 1, size(methods)
            t = 0.0_dp
            y = [1.0_dp, 0.0_dp]                    ! released from rest at q = 1 (57 degrees)
            e0 = systems(j)%s%energy(y)
            worst = 0.0_dp
            e_mid = 0.0_dp
            do k = 1, n_steps
                call methods(i)%m%step(systems(j)%s, t, y, dt)
                worst = max(worst, abs(systems(j)%s%energy(y) / e0 - 1.0_dp))
                if (k == n_steps / 2) e_mid = systems(j)%s%energy(y) / e0 - 1.0_dp
            end do
            print '(a12, 1x, a10, 3es15.3)', systems(j)%label, methods(i)%m%name, e_mid, &
                  systems(j)%s%energy(y) / e0 - 1.0_dp, worst
        end do
    end do
end program compare_integrators
```

**The design.** Two small abstract interfaces, `system_t` (rhs and energy) and `integrator_t` (step), decouple physics from numerics: any integrator can drive any system, and adding a new one of either kind touches no existing code. `mechanical_t` is an intermediate abstract type: it implements `rhs` once, in terms of a deferred `accel`, for all systems of the form q̈ = a(q).

**Where the polymorphism sits.** Dispatch happens once per **step** (`methods(i)%m%step`) and a few times inside it (`sys%rhs`), but the arithmetic inside each call is on arrays. For large systems (y with millions of entries) the dispatch overhead is negligible.

**Verlet and select type.** Velocity Verlet needs the q/p split and accelerations, which a general `system_t` doesn't provide. `select type` with `class is (mechanical_t)` checks this at run time and stops with a message otherwise. This is the honest use of `select type`: a capability check at an algorithm boundary.

**The (silenced) unused arguments.** Interfaces fix the argument lists, so some implementations don't use every argument (`t` for autonomous systems, `self` in the integrators). gfortran's `-Wextra` warns about unused dummy arguments; the `if (.false.)` lines mark them as deliberately unused. In practice you might drop `-Wunused-dummy-argument` for such code.

**Results.** Euler's energy error grows without bound: each step multiplies the oscillator's energy by exactly 1 + ω²Δt², so after 20 000 steps it is about 5 × 10²¹ times too large (the pendulum is eventually kicked over the top and whirls round). RK4's error is small (a few × 10⁻⁶) but **drifts** steadily, doubling between mid-run and the end, so it keeps growing in proportion to time. Verlet's error is larger at this step size but **bounded**: it oscillates within about ±6 × 10⁻⁴ for the whole run instead of accumulating, because the method is **symplectic** and exactly conserves a slightly perturbed energy. Run ten times longer and RK4's error is ten times larger while Verlet's band stays the same; for long molecular dynamics runs, bounded error wins. Module 16 explains the theory, and Module 26 uses Verlet for a full MD code.
:::
