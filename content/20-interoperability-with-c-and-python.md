---
title: Interoperability with C and Python
part: Part IV · Software Engineering
focus: ★★★ Core
time: 8 h
summary: The iso_c_binding module and the bind(c) attribute; interoperable kinds (c_int, c_double, c_char, …) and the value attribute; calling C library functions from Fortran (expm1, strlen, getenv, rename); strings across the boundary; C pointers, c_f_pointer and c_loc; callbacks with c_funloc, demonstrated with the C library's qsort; derived types that match C structs; exposing Fortran procedures to C with bind(c, name=…); arrays, row-major versus column-major, and the ISO_Fortran_binding.h descriptors; calling Fortran from Python with ctypes, f2py and NumPy. Project: a C-interop utility module (atomic file rename, strtod-based parsing, generic qsort, elapsed-time clock) and a bind(c) numerical library ready to be called from C and Python.
---

Fortran rarely lives alone. Numerical kernels written in Fortran are called from Python notebooks, C++ frameworks and Julia; Fortran programs call C libraries for file systems, networking, GPUs and graphics. Since Fortran 2003 this is **standardised**: the `iso_c_binding` module and the `bind(c)` attribute let Fortran and C call each other portably, with no compiler-specific name mangling or underscore guessing. And since almost every language can call C, C interoperability is also the route to Python, R and Julia.

## 20.1 iso_c_binding and bind(c)

The intrinsic module `iso_c_binding` provides kind parameters that match C types, and `bind(c)` gives a procedure the C calling convention and a C-visible name:

| Fortran | C |
|---|---|
| `integer(c_int)` | `int` |
| `integer(c_long)`, `integer(c_size_t)`, `integer(c_int64_t)` | `long`, `size_t`, `int64_t` |
| `real(c_float)`, `real(c_double)` | `float`, `double` |
| `complex(c_double_complex)` | `double _Complex` |
| `logical(c_bool)` | `_Bool` |
| `character(kind=c_char)` | `char` |
| `type(c_ptr)`, `type(c_funptr)` | `void *`, a function pointer |
| `integer(c_int), value :: n` | `int n` (passed by value) |
| `integer(c_int) :: n` | `int *n` (passed by reference: Fortran's default) |

Calling a C library function only needs an **interface block** that describes it. The C maths library has functions Fortran lacks, such as `expm1` and `log1p` (Module 14's accurate eˣ − 1 and log(1 + x)):

```fortran
module libm
    use, intrinsic :: iso_c_binding, only: c_double
    implicit none
    interface
        pure function expm1(x) bind(c, name='expm1')      ! double expm1(double x);
            import :: c_double
            real(c_double), value :: x
            real(c_double) :: expm1
        end function expm1
        pure function log1p(x) bind(c, name='log1p')      ! double log1p(double x);
            import :: c_double
            real(c_double), value :: x
            real(c_double) :: log1p
        end function log1p
        pure function c_hypot(x, y) bind(c, name='hypot') ! sqrt(x^2 + y^2) without overflow
            import :: c_double
            real(c_double), value :: x, y
            real(c_double) :: c_hypot
        end function c_hypot
    end interface
end module libm

program call_libm
    use, intrinsic :: iso_c_binding, only: c_double
    use libm
    implicit none
    real(c_double) :: x
    x = 1.0e-10_c_double
    print '(a, es24.16)', 'exp(x) - 1   = ', exp(x) - 1.0_c_double
    print '(a, es24.16)', 'expm1(x)     = ', expm1(x)
    print '(a, es24.16)', 'log(1 + x)   = ', log(1.0_c_double + x)
    print '(a, es24.16)', 'log1p(x)     = ', log1p(x)
    print '(a, es24.16e3)', 'hypot(3e200, 4e200) = ', c_hypot(3.0e200_c_double, 4.0e200_c_double)
end program call_libm
```

The exact values are 1.00000000005 × 10⁻¹⁰ and 9.9999999995 × 10⁻¹¹; the naive formulas keep only about 7 correct digits. `hypot` is also a Fortran 2008 intrinsic, so the interface gives the C function the Fortran name `c_hypot` (the `name=` decides the C symbol, the function name is what Fortran code calls); declaring a procedure called `hypot` would shadow the intrinsic, and gfortran warns about that. Points to notice:

- `value` makes the argument pass by value, as C expects for `double x`. Without it, Fortran would pass the address.
- `name='expm1'` gives the exact C symbol; it's case-sensitive.
- Declaring the interface `pure` is a promise you make about the C function; the compiler can't check it.
- The C library is linked automatically; other libraries need `-l` flags at link time.

## 20.2 Strings

C strings are arrays of `char` terminated by a null character; Fortran strings carry their length and are blank-padded. Crossing the boundary means adding or finding the terminator:

```fortran
program c_strings
    use, intrinsic :: iso_c_binding, only: c_char, c_null_char, c_size_t, c_int, c_ptr, c_associated, &
                                            c_f_pointer
    implicit none
    interface
        function strlen(s) bind(c, name='strlen')                ! size_t strlen(const char *s);
            import :: c_char, c_size_t
            character(kind=c_char), intent(in) :: s(*)
            integer(c_size_t) :: strlen
        end function strlen
        function getenv_c(name) bind(c, name='getenv')           ! char *getenv(const char *name);
            import :: c_char, c_ptr
            character(kind=c_char), intent(in) :: name(*)
            type(c_ptr) :: getenv_c
        end function getenv_c
        function abs_c(i) bind(c, name='abs')
            import :: c_int
            integer(c_int), value :: i
            integer(c_int) :: abs_c
        end function abs_c
    end interface
    character(len=:, kind=c_char), allocatable :: s
    type(c_ptr) :: p
    character(kind=c_char), pointer :: chars(:)
    integer :: n

    s = 'Fortran' // c_null_char                                 ! terminate before passing to C
    print '(a, i0)', 'strlen("Fortran") = ', strlen(s)
    print '(a, i0)', 'abs(-42) = ', abs_c(-42_c_int)

    p = getenv_c('HOME' // c_null_char)
    if (c_associated(p)) then                                    ! NULL if the variable isn't set
        call c_f_pointer(p, chars, [4096])                       ! view the C string as a char array
        n = index(transfer(chars(1:4096), repeat(' ', 4096)), c_null_char) - 1
        print '(2a)', 'HOME = ', transfer(chars(1:n), repeat(' ', n))
    else
        print '(a)', 'HOME is not set'
    end if
end program c_strings
```

A `character(len=*)` actual argument may be passed to a `character(kind=c_char) :: s(*)` dummy (a sequence of single characters): that special rule makes string passing easy. Getting a string *back* from C is harder: C returns a pointer, which `c_f_pointer` turns into a Fortran array pointer of characters; you then search for the terminator. (For environment variables specifically, the Fortran intrinsic `get_environment_variable` is simpler and portable; `getenv` is used here to demonstrate the technique. The 4096-character view is an assumption about the maximum length, which is the kind of unchecked promise C interfaces require.)

:::quiz single
The C prototype is `void update(double *x, int n);`. Which Fortran interface matches it?
- [ ] `real(c_double), value :: x` and `integer(c_int) :: n`
- [x] `real(c_double) :: x(*)` and `integer(c_int), value :: n`
- [ ] `real(c_double) :: x(:)` and `integer(c_int) :: n`, both by reference
- [ ] `type(c_ptr), value :: x` and `integer, value :: n`, with default kinds
> `double *x` is an address, which a Fortran array dummy passed by reference provides; `int n` is passed by value, so it needs `value` and the interoperable kind `c_int`. (`type(c_ptr), value` would also work for x, but `integer` must still be `c_int`; and an assumed-shape `x(:)` would make C receive a descriptor, not a plain pointer.)
:::

:::mem c_f_pointer gives a typed Fortran view of C memory
```fortran
p = getenv_c('HOME' // c_null_char)
call c_f_pointer(p, chars, [4096])
n = index(transfer(chars(1:4096), repeat(' ', 4096)), c_null_char) - 1
```
@ 1 | C returns a bare address of type c_ptr into memory owned by the C library
stack main
  p : type(c_ptr) -> #e1 *
  chars : char_ptr -> NULL
static
  #e1 : char[6] = '/' | 'r' | 'o' | 'o' | 't' | NUL
@ 2 | c_f_pointer attaches a Fortran pointer (with a shape) to the same bytes: nothing is copied
stack main
  p : type(c_ptr) -> #e1
  chars : char_ptr -> #e1 *
static
  #e1 : char[6] = '/' | 'r' | 'o' | 'o' | 't' | NUL
@ 3 | The terminating NUL marks the end: n = 5 characters
stack main
  p : type(c_ptr) -> #e1
  chars : char_ptr -> #e1
  n : integer = 5 *
static
  #e1 : char[6] = '/' | 'r' | 'o' | 'o' | 't' | NUL
:::

## 20.3 Pointers, callbacks and qsort

`type(c_ptr)` holds a C address. `c_loc(x)` takes the address of a Fortran `target`; `c_f_pointer(cptr, fptr, shape)` turns a C address into a typed Fortran pointer; `c_funloc(proc)` gives the address of a `bind(c)` procedure, so Fortran procedures can be passed to C as **callbacks**. The C library's `qsort` sorts arrays of anything, calling a comparison function that receives two `const void *`:

```fortran
module sorting_c
    use, intrinsic :: iso_c_binding
    implicit none
    interface
        subroutine qsort(base, nmemb, size, compar) bind(c, name='qsort')
            import :: c_ptr, c_size_t, c_funptr
            type(c_ptr), value :: base
            integer(c_size_t), value :: nmemb, size
            type(c_funptr), value :: compar
        end subroutine qsort
    end interface

    type, bind(c) :: atom_t                        ! interoperable: matches a C struct
        integer(c_int) :: z
        real(c_double) :: x, y, zpos
    end type atom_t
contains
    integer(c_int) function compare_doubles(a, b) bind(c)
        type(c_ptr), value :: a, b
        real(c_double), pointer :: x, y
        call c_f_pointer(a, x)
        call c_f_pointer(b, y)
        compare_doubles = merge(-1_c_int, merge(1_c_int, 0_c_int, x > y), x < y)
    end function compare_doubles

    integer(c_int) function compare_atoms_by_x(a, b) bind(c)
        type(c_ptr), value :: a, b
        type(atom_t), pointer :: p, q
        call c_f_pointer(a, p)
        call c_f_pointer(b, q)
        compare_atoms_by_x = merge(-1_c_int, merge(1_c_int, 0_c_int, p%x > q%x), p%x < q%x)
    end function compare_atoms_by_x
end module sorting_c

program qsort_demo
    use sorting_c
    implicit none
    real(c_double), target :: v(8)
    type(atom_t), target :: atoms(4)
    v = [3.5_c_double, -1.0_c_double, 2.0_c_double, 9.0_c_double, 0.0_c_double, 2.0_c_double, &
         -7.5_c_double, 4.0_c_double]
    call qsort(c_loc(v), size(v, kind=c_size_t), c_sizeof(v(1)), c_funloc(compare_doubles))
    print '(a, 8f6.1)', 'sorted: ', v

    atoms = [atom_t(8, 1.2_c_double, 0.0_c_double, 0.0_c_double), atom_t(1, -0.5_c_double, 0.1_c_double, 0.0_c_double), &
             atom_t(6, 0.3_c_double, 0.0_c_double, 0.2_c_double), atom_t(1, 2.0_c_double, 0.0_c_double, 0.0_c_double)]
    call qsort(c_loc(atoms), size(atoms, kind=c_size_t), c_sizeof(atoms(1)), c_funloc(compare_atoms_by_x))
    print '(a, 4i3)', 'atomic numbers ordered by x: ', atoms%z
    print '(a, i0, a)', 'sizeof(atom_t) = ', c_sizeof(atoms(1)), ' bytes (4 + padding 4 + 3 x 8)'
end program qsort_demo
```

`qsort` knows nothing about the elements except their size: it moves bytes and asks the callback which of two elements is smaller. The callback gets two `void *`, converts them to typed Fortran pointers with `c_f_pointer`, and returns −1, 0 or +1. The type `atom_t` has `bind(c)`, so its layout (including the 4 bytes of padding after the integer, to align the doubles) matches the C struct `struct { int z; double x, y, zpos; }`.

## 20.4 Calling Fortran from C

Give a Fortran procedure `bind(c, name='…')` and it becomes an ordinary C function. Arrays are passed as a pointer plus explicit sizes:

```fortran
module numlib
    use, intrinsic :: iso_c_binding, only: c_int, c_double
    implicit none
contains
    !> C prototype: double trapz(int n, const double *x, const double *y);
    real(c_double) function trapz(n, x, y) bind(c, name='trapz')
        integer(c_int), value :: n
        real(c_double), intent(in) :: x(n), y(n)              ! explicit shape: just a pointer in C
        trapz = sum(0.5_c_double * (y(2:n) + y(1:n - 1)) * (x(2:n) - x(1:n - 1)))
    end function trapz

    !> C prototype: void scale_matrix(int rows, int cols, double *a, double s);
    subroutine scale_matrix(rows, cols, a, s) bind(c, name='scale_matrix')
        integer(c_int), value :: rows, cols
        real(c_double), intent(inout) :: a(cols, rows)        ! note the swapped dimensions!
        real(c_double), value :: s
        a = s * a
    end subroutine scale_matrix
end module numlib

program use_numlib_from_fortran
    use numlib
    implicit none
    real(c_double) :: x(101), y(101)
    integer :: i
    x = [(0.01_c_double * i, i = 0, 100)]
    y = x**2
    print '(a, f10.6)', 'trapz(x^2, 0..1) = ', trapz(101_c_int, x, y)
end program use_numlib_from_fortran
```

From C, after `gfortran -c numlib.f90` and `gcc main.c numlib.o -lgfortran`:

```c
#include <stdio.h>
double trapz(int n, const double *x, const double *y);
void scale_matrix(int rows, int cols, double *a, double s);

int main(void) {
    double x[3] = {0.0, 0.5, 1.0}, y[3] = {0.0, 0.25, 1.0};
    double a[2][3] = {{1, 2, 3}, {4, 5, 6}};          /* row-major: a[row][col] */
    printf("%f\n", trapz(3, x, y));
    scale_matrix(2, 3, &a[0][0], 10.0);
    printf("%f\n", a[1][2]);                           /* 60.0 */
    return 0;
}
```

**Row-major versus column-major.** C stores `a[2][3]` row by row; Fortran stores arrays column by column. The same block of memory seen from Fortran is therefore the **transpose**: declare it as `a(cols, rows)`, and C's `a[i][j]` is Fortran's `a(j+1, i+1)`. Swapping the dimension order (rather than copying or transposing the data) is the standard solution. NumPy arrays can be either: `order='F'` (Fortran) or the default `order='C'`.

**Assumed-shape arrays and descriptors.** Since Fortran 2018, a `bind(c)` procedure can also take assumed-shape (`x(:)`), assumed-rank (`x(..)`), allocatable and pointer dummies; C then receives a `CFI_cdesc_t *` descriptor, defined in the header `ISO_Fortran_binding.h`, carrying the address, rank, extents and strides. That's how C code can work with Fortran array sections without copying.

:::exercise A C-callable routine for a row-major matrix
Write a `bind(c, name='row_sums')` subroutine in a module `cmatrix` with the C prototype

```c
void row_sums(int rows, int cols, const double *a, double *sums);
```

where `a` is a C (row-major) matrix `double a[rows][cols]` and `sums[i]` must receive the sum of row i. Declare the Fortran dummy array so that the memory layout matches, and compute the sums with one whole-array intrinsic. The test calls it exactly as C would: it stores the C matrix [[1, 2, 3], [4, 5, 6]] in memory row by row.

```fortran starter
module cmatrix
    use, intrinsic :: iso_c_binding, only: c_int, c_double
    implicit none
contains
    subroutine row_sums(rows, cols, a, sums) bind(c, name='row_sums')
        integer(c_int), value :: rows, cols
        real(c_double), intent(in) :: a(rows, cols)
        real(c_double), intent(out) :: sums(rows)
        sums = sum(a, dim=2)
    end subroutine row_sums
end module cmatrix
```

```fortran solution
module cmatrix
    use, intrinsic :: iso_c_binding, only: c_int, c_double
    implicit none
contains
    subroutine row_sums(rows, cols, a, sums) bind(c, name='row_sums')
        integer(c_int), value :: rows, cols
        real(c_double), intent(in) :: a(cols, rows)      ! C's a[i][j] is Fortran's a(j+1, i+1)
        real(c_double), intent(out) :: sums(rows)
        sums = sum(a, dim=1)                             ! a C row is a Fortran column
    end subroutine row_sums
end module cmatrix
```

```fortran tests
program test_cmatrix
    use cmatrix
    use check_mod
    implicit none
    real(c_double) :: mem(6), s(2), big(12), s3(3)
    mem = [1.0_c_double, 2.0_c_double, 3.0_c_double, 4.0_c_double, 5.0_c_double, 6.0_c_double]  ! row by row
    call row_sums(2_c_int, 3_c_int, mem, s)
    call check_close('row sums of [[1,2,3],[4,5,6]]', s, [6.0_c_double, 15.0_c_double], 0.0_c_double)
    big = [1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3] * 1.0_c_double                  ! 3 rows of 4
    call row_sums(3_c_int, 4_c_int, big, s3)
    call check_close('3 x 4 matrix', s3, [4.0_c_double, 8.0_c_double, 12.0_c_double], 0.0_c_double)
    call check_done()
end program test_cmatrix
```

**Line by line.** A C matrix `a[rows][cols]` stores each row contiguously. Fortran stores each *column* contiguously, so the same memory is a Fortran array with `cols` elements per column and `rows` columns: `a(cols, rows)`. Each C row is then a Fortran column, and summing over the first dimension (`dim=1`) adds up the elements of each C row. The starter declares `a(rows, cols)`, which reinterprets the memory column-major and silently mixes up the rows. No data are copied or transposed in either direction; only the declaration changes. The test passes a plain 1-D array as the actual argument, which is allowed for an explicit-shape dummy (sequence association), exactly as C passes a pointer to the first element.
:::

## 20.5 Fortran from Python

Python (with NumPy) is now the most common front end to Fortran numerical code. Three routes:

- **ctypes / cffi**: load the shared library of a `bind(c)` module (`gfortran -shared -fPIC numlib.f90 -o libnumlib.so`) and call it, declaring the C prototypes in Python. No build tools beyond the compiler.
- **f2py** (part of NumPy): reads Fortran source (even without `bind(c)`), generates a Python extension module, and handles NumPy arrays, including memory order, automatically. `python -m numpy.f2py -c numlib.f90 -m numlib` and then `import numlib`.
- **Cython**, **pybind11** (through C++) or **Fortran-Python bridges** in larger projects.

```python
import ctypes
import numpy as np

lib = ctypes.CDLL("./libnumlib.so")
lib.trapz.restype = ctypes.c_double
lib.trapz.argtypes = [ctypes.c_int,
                      np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
                      np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")]

x = np.linspace(0.0, 1.0, 101)
print(lib.trapz(x.size, x, x**2))            # 0.33335

a = np.arange(6.0).reshape(2, 3)             # C order, 2 rows x 3 columns
lib.scale_matrix.argtypes = [ctypes.c_int, ctypes.c_int,
                             np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
                             ctypes.c_double]
lib.scale_matrix(2, 3, a, 10.0)              # scales in place
```

The runner in this course compiles Fortran only, so the C and Python snippets above are for your own machine.

:::quiz multi
Which statements about Fortran–C interoperability are correct?
- [x] Without the `value` attribute, a `bind(c)` dummy argument corresponds to a C pointer argument
- [x] A C array `double a[3][4]` should be declared in Fortran as `real(c_double) :: a(4, 3)`
- [ ] Fortran strings passed to C are automatically null-terminated
- [x] A Fortran procedure passed to `qsort` as a callback must have the `bind(c)` attribute
- [ ] `c_loc` can be applied to any Fortran variable, even without `target`
> You must append `c_null_char` yourself. `c_loc` needs a variable with the `target` (or `pointer`) attribute, like Fortran pointers do.
:::

:::exercise Wrap a C function safely
The C library function `strtod` converts the start of a string to a double and reports, through its second argument, where the conversion stopped:

```c
double strtod(const char *str, char **endptr);
```

In a module `cparse`, write an interface for `strtod` (`endptr` is a `type(c_ptr)` passed by reference, i.e. without `value`), and a Fortran function `parse_double(text, value, n_used)` that returns `.true.` if a number could be read, puts the number in `value`, and returns in `n_used` how many characters `strtod` consumed. Compute `n_used` from the addresses: convert `c_loc` of the first character and the returned `endptr` to integers with `transfer(…, 0_c_intptr_t)` and subtract. Pass `strtod` a null-terminated `target` copy of `text`.

```fortran starter
module cparse
    use, intrinsic :: iso_c_binding
    implicit none
contains
    logical function parse_double(text, value, n_used)
        character(len=*), intent(in) :: text
        real(c_double), intent(out) :: value
        integer, intent(out) :: n_used
        value = 0.0_c_double
        n_used = len(text)
        parse_double = .false.
    end function parse_double
end module cparse
```

```fortran solution
module cparse
    use, intrinsic :: iso_c_binding
    implicit none
    interface
        function strtod(str, endptr) bind(c, name='strtod')
            import :: c_char, c_ptr, c_double
            character(kind=c_char), intent(in) :: str(*)
            type(c_ptr) :: endptr                       ! char **endptr: a pointer passed by reference
            real(c_double) :: strtod
        end function strtod
    end interface
contains
    logical function parse_double(text, value, n_used)
        character(len=*), intent(in) :: text
        real(c_double), intent(out) :: value
        integer, intent(out) :: n_used
        character(kind=c_char), target, allocatable :: buf(:)
        type(c_ptr) :: endptr
        integer :: i
        allocate (buf(len(text) + 1))
        do i = 1, len(text)
            buf(i) = text(i:i)
        end do
        buf(len(text) + 1) = c_null_char
        value = strtod(buf, endptr)
        n_used = int(transfer(endptr, 0_c_intptr_t) - transfer(c_loc(buf(1)), 0_c_intptr_t))
        parse_double = n_used > 0                       ! endptr == str means nothing was converted
    end function parse_double
end module cparse
```

```fortran tests
program test_cparse
    use cparse
    use check_mod
    implicit none
    real(c_double) :: v
    integer :: n
    call check('plain number', parse_double('3.25', v, n))
    call check_close('value 3.25', v, 3.25_c_double, 0.0_c_double)
    call check_eq('4 characters used', n, 4)
    call check('number followed by units', parse_double('  -1.5e3 K', v, n))
    call check_close('value -1500', v, -1500.0_c_double, 0.0_c_double)
    call check_eq('leading blanks and number consumed', n, 8)
    call check('no number at all', .not. parse_double('kelvin', v, n))
    call check_eq('nothing used', n, 0)
    call check('C also understands hex floats', parse_double('0x1.8p1', v, n))
    call check_close('0x1.8p1 = 3', v, 3.0_c_double, 0.0_c_double)
    call check_done()
end program test_cparse
```

**Line by line.** `char **endptr` is a pointer to a `char *`: in Fortran, a `type(c_ptr)` passed by reference (no `value`), so `strtod` can write the address where it stopped into our variable. The text is copied into a `target` array of `c_char` with a terminating null, so `c_loc(buf(1))` is a valid address and the string is properly terminated. Subtracting the two addresses, converted to integers of kind `c_intptr_t` with `transfer`, gives the number of characters consumed: if it's zero, `strtod` found no number. Unlike Fortran's list-directed `read`, `strtod` tells you exactly where the number ends, which is what a tokenizer needs (here, to know that " K" follows the value), and it accepts C syntax such as hexadecimal floats.
:::

## Challenge questions

**1.** A Fortran subroutine `subroutine f(n, x)` without `bind(c)` works when called from C on one compiler as `f_(&n, x)` but not on another. Why, and what's the portable solution?

:::answer Answer
Without `bind(c)`, the linker name of a Fortran procedure is compiler-specific: gfortran appends an underscore (`f_`), some compilers use upper case (`F`) or two underscores, and module procedures get mangled names like `__mymod_MOD_f`. Hidden arguments (string lengths, for example) also differ. Adding `bind(c, name='f')` fixes the symbol name and the calling convention in a standard way, and using interoperable kinds (`c_int`, `c_double`) and `value` where appropriate makes the argument passing match the C prototype exactly on every compiler.
:::

**2.** A Python user passes a 2-D NumPy array created with `np.zeros((100, 3))` to a Fortran routine expecting `x(100, 3)`, and the results are scrambled. What happened, and what are two fixes?

:::answer Answer
NumPy arrays are row-major (C order) by default: the 3 values of each row are adjacent in memory. Fortran interprets the same memory column-major, so it sees a 3 × 100 array laid out differently: the values are permuted. Fixes: create or convert the array in Fortran order (`np.asfortranarray(x)` or `np.zeros((100, 3), order='F')`), which makes the layouts agree; or declare the Fortran dummy as `x(3, 100)` and work with the transposed indexing. f2py does the first automatically (copying if needed, which costs memory and time for large arrays).
:::

**3.** Why must a Fortran callback passed to `qsort` be declared `bind(c)`, and why can't `qsort` sort a Fortran array of a type with allocatable components?

:::answer Answer
`qsort` calls the comparator with the C calling convention, passing two `const void *` by value; only a `bind(c)` procedure with `type(c_ptr), value` arguments is guaranteed to match that convention. As for the second part, `qsort` moves elements by copying their bytes. A type with allocatable components contains descriptors pointing to separately allocated memory; byte copies would duplicate and swap descriptors without Fortran's knowledge, which can corrupt memory management (double frees, leaks). Only interoperable (`bind(c)`) types, whose values are plain bytes, are safe to hand to C this way.
:::

## Module project: a C-interop utility toolkit

**Goal.** Collect the useful C library functions a Fortran simulation needs into one module, `posix_utils`, with clean Fortran interfaces that hide the C details:

- `atomic_rename(from, to, ok)`: POSIX `rename`, which atomically replaces the target (the safe checkpoint pattern of Module 13);
- `remove_file(name, ok)`;
- `wall_seconds()`: a high-resolution wall clock from `clock_gettime`, using an interoperable `struct timespec`;
- `sort_reals(x)` and `sort_index(x, idx)` built on `qsort`, the latter sorting an array of (value, index) records;
- a driver that writes a checkpoint safely, times a large sort, and checks the results.

:::answer Full solution with line-by-line explanation
```fortran
module posix_utils
    use, intrinsic :: iso_c_binding
    implicit none
    private
    public :: atomic_rename, remove_file, wall_seconds, sort_reals, sort_index

    type, bind(c) :: timespec_t                      ! struct timespec { time_t tv_sec; long tv_nsec; };
        integer(c_int64_t) :: tv_sec                 ! time_t is 64-bit on current Linux and macOS
        integer(c_long) :: tv_nsec
    end type timespec_t

    type, bind(c) :: keyed_t                         ! a (value, original index) record for qsort
        real(c_double) :: key
        integer(c_int) :: idx
    end type keyed_t

    integer(c_int), parameter :: clock_monotonic = 1  ! CLOCK_MONOTONIC on Linux

    interface
        integer(c_int) function c_rename(old, new) bind(c, name='rename')
            import :: c_int, c_char
            character(kind=c_char), intent(in) :: old(*), new(*)
        end function c_rename
        integer(c_int) function c_remove(path) bind(c, name='remove')
            import :: c_int, c_char
            character(kind=c_char), intent(in) :: path(*)
        end function c_remove
        integer(c_int) function c_clock_gettime(clk, ts) bind(c, name='clock_gettime')
            import :: c_int, timespec_t
            integer(c_int), value :: clk
            type(timespec_t), intent(out) :: ts
        end function c_clock_gettime
        subroutine c_qsort(base, nmemb, size, compar) bind(c, name='qsort')
            import :: c_ptr, c_size_t, c_funptr
            type(c_ptr), value :: base
            integer(c_size_t), value :: nmemb, size
            type(c_funptr), value :: compar
        end subroutine c_qsort
    end interface

contains

    subroutine atomic_rename(from, to, ok)
        character(len=*), intent(in) :: from, to
        logical, intent(out) :: ok
        ok = c_rename(from // c_null_char, to // c_null_char) == 0
    end subroutine atomic_rename

    subroutine remove_file(name, ok)
        character(len=*), intent(in) :: name
        logical, intent(out) :: ok
        ok = c_remove(name // c_null_char) == 0
    end subroutine remove_file

    real(c_double) function wall_seconds()
        type(timespec_t) :: ts
        if (c_clock_gettime(clock_monotonic, ts) /= 0) error stop 'clock_gettime failed'
        wall_seconds = real(ts%tv_sec, c_double) + 1.0e-9_c_double * real(ts%tv_nsec, c_double)
    end function wall_seconds

    integer(c_int) function cmp_double(a, b) bind(c)
        type(c_ptr), value :: a, b
        real(c_double), pointer :: x, y
        call c_f_pointer(a, x)
        call c_f_pointer(b, y)
        cmp_double = merge(-1_c_int, merge(1_c_int, 0_c_int, x > y), x < y)
    end function cmp_double

    integer(c_int) function cmp_keyed(a, b) bind(c)  ! ties broken by original index: a stable order
        type(c_ptr), value :: a, b
        type(keyed_t), pointer :: p, q
        call c_f_pointer(a, p)
        call c_f_pointer(b, q)
        if (p%key < q%key) then
            cmp_keyed = -1
        else if (p%key > q%key) then
            cmp_keyed = 1
        else
            cmp_keyed = merge(-1_c_int, merge(1_c_int, 0_c_int, p%idx > q%idx), p%idx < q%idx)
        end if
    end function cmp_keyed

    subroutine sort_reals(x)
        real(c_double), intent(inout), target, contiguous :: x(:)
        if (size(x) < 2) return
        call c_qsort(c_loc(x), size(x, kind=c_size_t), c_sizeof(x(1)), c_funloc(cmp_double))
    end subroutine sort_reals

    subroutine sort_index(x, idx)
        real(c_double), intent(in) :: x(:)
        integer, intent(out) :: idx(:)
        type(keyed_t), allocatable, target :: rec(:)
        integer :: i
        allocate (rec(size(x)))
        do i = 1, size(x)
            rec(i) = keyed_t(x(i), int(i, c_int))
        end do
        if (size(x) > 1) call c_qsort(c_loc(rec), size(rec, kind=c_size_t), c_sizeof(rec(1)), &
                                      c_funloc(cmp_keyed))
        idx = rec%idx
    end subroutine sort_index

end module posix_utils

program toolkit_demo
    use, intrinsic :: iso_c_binding, only: c_double
    use posix_utils
    implicit none
    real(c_double), allocatable :: x(:), y(:)
    integer, allocatable :: idx(:)
    real(c_double) :: t0, t1
    logical :: ok, exists
    integer :: u, i, n

    ! --- safe checkpointing: write to a temporary file, then rename over the old one
    open (newunit=u, file='state.chk.tmp', status='replace', action='write')
    write (u, '(a)') 'step 1000, everything consistent'
    close (u)
    call atomic_rename('state.chk.tmp', 'state.chk', ok)
    inquire (file='state.chk', exist=exists)
    print '(a, l1, a, l1)', 'rename ok: ', ok, ', checkpoint exists: ', exists
    call atomic_rename('no_such_file', 'x', ok)
    print '(a, l1)', 'renaming a missing file fails cleanly: ', .not. ok
    call remove_file('state.chk', ok)
    print '(a, l1)', 'removed: ', ok

    ! --- sorting with qsort, timed with clock_gettime
    n = 2000000
    allocate (x(n))
    call random_number(x)
    y = x
    t0 = wall_seconds()
    call sort_reals(y)
    t1 = wall_seconds()
    print '(/, a, i0, a, f7.3, a)', 'qsort of ', n, ' doubles: ', t1 - t0, ' s'
    print '(a, l1)', 'sorted: ', all(y(2:) >= y(:n - 1))

    allocate (idx(n))
    t0 = wall_seconds()
    call sort_index(x, idx)
    t1 = wall_seconds()
    print '(a, f7.3, a)', 'index sort:            ', t1 - t0, ' s'
    print '(a, l1)', 'x(idx) equals the sorted copy: ', all(abs(x(idx) - y) <= 0.0_c_double)
    print '(a, l1)', 'stable on ties: ', all([(idx(i) < idx(i + 1) .or. x(idx(i)) < x(idx(i + 1)), i = 1, 1000)])
end program toolkit_demo
```

**Hiding C.** Callers see ordinary Fortran: `call atomic_rename('a', 'b', ok)`. The C names are renamed (`c_rename`, `c_qsort`) and kept private, and null-terminated copies of the strings are made inside the wrappers with `// c_null_char`.

**rename.** POSIX `rename` atomically replaces the destination if it exists: other processes see either the complete old checkpoint or the complete new one, never a half-written file. This is the safe-save pattern that Module 13 had to emulate by copying bytes. It returns 0 on success and −1 on failure (the reason is in C's `errno`).

**clock_gettime.** The C function fills a `struct timespec`, matched by the interoperable type `timespec_t`. Its layout is platform-specific: `time_t` is a 64-bit integer on current Linux and macOS systems, which is an assumption to check on other platforms. `CLOCK_MONOTONIC` (value 1 on Linux) never jumps backwards, unlike the time of day, so it's the right clock for measuring intervals. (Fortran's `system_clock` with an `int64` count is the portable alternative.)

**qsort-based sorting.** `sort_reals` sorts in place: the dummy is `contiguous` and `target`, so `c_loc` gives the address of the whole array (a non-contiguous section passed by the caller is copied into a contiguous temporary by the compiler). `sort_index` builds an array of interoperable `(key, idx)` records, sorts the records, and reads off the indices. Since `qsort` isn't stable, the comparator breaks ties by the original index, which makes the result stable and deterministic.

**Extensions.** Wrap `errno` and `strerror` to report why a `rename` failed; add `mkdir` (`int mkdir(const char *, mode_t)`) to create output directories; write a C header file declaring the `bind(c)` procedures of Module 20.4 and compile a C program against them on your own machine; load the same functions from Python with ctypes and compare the speed of the qsort-based sort with `numpy.sort`.
:::
