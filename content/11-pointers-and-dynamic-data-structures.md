---
title: Pointers and Dynamic Data Structures
part: Part II · Modern Fortran
focus: ★★☆ Important
time: 7 h
summary: What a Fortran pointer is (an alias with a descriptor, not an address you do arithmetic on); target, pointer assignment =>, associated and nullify; pointers to array sections and rank remapping; why allocatable beats pointer for owning memory, and the leaks and dangling pointers pointers allow; procedure pointers and callbacks; linked lists, trees and graphs with pointer components; recursion over linked structures. Project: a binary search tree of words with insertion, lookup, in-order traversal, height and cleanup, used to count word frequencies in a text read from standard input.
---

A Fortran **pointer** is not a C pointer. It's an **alias**: another name for an existing variable or array section, carrying its own descriptor (bounds and strides), with no pointer arithmetic. Pointers are needed for two things allocatables can't do: **referring** to data owned by something else, and building **linked structures** (lists, trees, graphs) whose nodes refer to each other.

## 11.1 Pointers and targets

```fortran
program pointer_basics
    implicit none
    real, target :: a(6) = [1., 2., 3., 4., 5., 6.]
    real, target :: x = 10.0
    real, pointer :: p => null()            ! a scalar pointer, initially disassociated
    real, pointer :: v(:) => null()         ! an array pointer

    print '(a, l1)', 'associated(p) at start: ', associated(p)
    p => x                                  ! pointer assignment: p is now another name for x
    p = 20.0                                ! ordinary assignment: changes x through p
    print '(a, f5.1)', 'x after p = 20: ', x

    v => a(2:6:2)                           ! v aliases the section a(2), a(4), a(6)
    v = 0.0
    print '(a, 6f4.0)', 'a after v = 0: ', a
    print '(a, i0, a, i0)', 'lbound(v) = ', lbound(v, 1), ', size(v) = ', size(v)
    print '(a, l1)', 'v associated with a(2:6:2)? ', associated(v, a(2:6:2))

    nullify (p)                             ! or: p => null()
    print '(a, l1)', 'associated(p) after nullify: ', associated(p)
end program pointer_basics
```

- A pointer may only point to a variable with the **`target`** attribute (or to another pointer's target, or to memory allocated through a pointer). This tells the compiler which variables may be aliased, so it can optimise the rest freely.
- `p => x` (**pointer assignment**) makes `p` an alias; `p = 20.0` (**ordinary assignment**) writes through it to the target. Mixing them up is the most common pointer bug.
- `associated(p)` tells whether `p` points somewhere; `associated(p, t)` whether it points to `t`. **Always initialise pointers** with `=> null()`: an uninitialised pointer has an *undefined* association status, and even `associated` on it is invalid.
- An array pointer to a section carries the section's strides; its lower bounds start at 1 unless you give them: `v(0:) => a(2:6:2)`.

## 11.2 Rank remapping

A pointer can view contiguous data with a different shape, a cheap way to treat a 1-D buffer as a matrix, with no copy. The target of a rank-remapping pointer assignment must be rank 1 or *simply contiguous* (contiguous in a way the compiler can see at compile time):

```fortran
program remap
    implicit none
    real, target :: buffer(12)
    real, pointer :: m(:, :) => null(), flat(:) => null()
    integer :: i
    buffer = [(real(i), i = 1, 12)]
    m(1:3, 1:4) => buffer                  ! a 3x4 view of the buffer, no copy
    print '(a, 4f5.0)', 'row 2 of m: ', m(2, :)
    m(:, 4) = -1.0                          ! writes through to buffer(10:12)
    flat(1:6) => buffer(7:12)               ! a 1-D window onto part of the buffer
    print '(a, 6f4.0)', 'flat: ', flat
    print '(a, 12f4.0)', 'buffer: ', buffer
end program remap
```

## 11.3 Allocatable or pointer?

You can also `allocate` memory through a pointer. Don't, unless you need to:

| | `allocatable` | `pointer` |
|---|---|---|
| Owns its memory | always | sometimes; nobody knows who should free it |
| Freed automatically | yes, when it goes out of scope | **never**: you must `deallocate` it |
| Assignment `a = b` | deep copy | copies values into the target (`=>` copies the alias) |
| Can alias other data | no (so the compiler optimises better) | yes |
| Contiguous | always | not necessarily |
| Can be undefined | no (allocated or not) | yes, if never initialised |

Pointers make two classic bugs possible:

```fortran
program pointer_bugs
    implicit none
    real, pointer :: p(:) => null(), q(:) => null()

    allocate (p(1000))
    p => null()             ! BUG 1: memory leak; the 1000 reals are unreachable but never freed

    allocate (p(10))
    q => p                  ! q and p alias the same memory
    deallocate (p)          ! frees it and nullifies p...
    print *, associated(q)  ! BUG 2: ...but q is now dangling; this prints T, and using q is undefined
end program pointer_bugs
```

gfortran compiles this with no warning at all, even with `-Wall -Wextra -fcheck=all`: the compiler can't track who owns pointer memory. Tools such as Valgrind and AddressSanitizer find them at run time (Module 19). Rule of thumb: **use allocatable to own memory; use pointers to refer to memory that something else owns**, or inside a data structure whose module controls allocation and deallocation completely.

:::quiz single
After `real, target :: t(4) = 0.`, `real, pointer :: p(:)`, `p => t(2:3)` and then `p = 5.`, what is `t`?
- [ ] `[0., 0., 0., 0.]`, because `p = 5.` makes p point to a new value
- [x] `[0., 5., 5., 0.]`
- [ ] `[5., 5., 5., 5.]`
- [ ] A compile-time error, because p has no memory of its own
> `p => t(2:3)` makes p an alias for elements 2 and 3; the ordinary assignment `p = 5.` writes through the alias into t.
:::

:::quiz multi
Which statements about allocatable arrays and pointers are correct?
- [x] A local allocatable array is deallocated automatically when the procedure returns
- [ ] Memory allocated through a local pointer is freed when the procedure returns
- [x] `b = a` for allocatables copies the data; `q => p` for pointers makes q another name for p's target
- [x] Pointer targets need the `target` attribute unless they were allocated through a pointer
- [ ] `associated(p)` is safe to call on a pointer that was never initialised
> Pointer memory is never freed for you; leaving a procedure without deallocating it leaks the memory. An uninitialised pointer has undefined status, so always write `=> null()` in its declaration.
:::

## 11.4 Procedure pointers

A **procedure pointer** holds a procedure, chosen at run time. It's declared with an interface and can be a variable or a component of a type, which makes callbacks and strategy selection easy without object orientation:

```fortran
module math_functions
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    abstract interface
        pure real(dp) function real_func(x)
            import :: dp
            real(dp), intent(in) :: x
        end function real_func
    end interface
contains
    pure real(dp) function square(x)
        real(dp), intent(in) :: x
        square = x * x
    end function square
    pure real(dp) function gaussian(x)
        real(dp), intent(in) :: x
        gaussian = exp(-x * x)
    end function gaussian
end module math_functions

program procedure_pointers
    use math_functions
    implicit none
    procedure(real_func), pointer :: f => null()
    character(len=8) :: names(2) = [character(len=8) :: 'square', 'gaussian']
    integer :: i
    do i = 1, 2
        select case (trim(names(i)))            ! choose the function by name at run time
        case ('square')
            f => square
        case ('gaussian')
            f => gaussian
        end select
        print '(a8, a, f8.5)', names(i), ': f(0.5) = ', f(0.5_dp)
    end do
end program procedure_pointers
```

## 11.5 Linked lists

A node that contains a pointer to another node of the same type gives a **linked list**: insertion and removal anywhere are O(1), at the cost of slow random access and scattered memory. The module controls all allocation and deallocation:

```fortran
module int_list
    implicit none
    private
    public :: list_t

    type :: node_t
        integer :: value
        type(node_t), pointer :: next => null()
    end type node_t

    type :: list_t
        private
        type(node_t), pointer :: head => null()
        integer :: n = 0
    contains
        procedure :: push_front, print_all, reverse, clear, length
    end type list_t

contains
    subroutine push_front(self, v)
        class(list_t), intent(inout) :: self
        integer, intent(in) :: v
        type(node_t), pointer :: node
        allocate (node)
        node%value = v
        node%next => self%head                  ! the new node points to the old first node
        self%head => node
        self%n = self%n + 1
    end subroutine push_front

    subroutine print_all(self)
        class(list_t), intent(in) :: self
        type(node_t), pointer :: cur
        cur => self%head
        do while (associated(cur))
            write (*, '(i0, 1x)', advance='no') cur%value
            cur => cur%next
        end do
        print *
    end subroutine print_all

    subroutine reverse(self)                    ! in place, by relinking: no allocation
        class(list_t), intent(inout) :: self
        type(node_t), pointer :: prev, cur, nxt
        prev => null()
        cur => self%head
        do while (associated(cur))
            nxt => cur%next
            cur%next => prev
            prev => cur
            cur => nxt
        end do
        self%head => prev
    end subroutine reverse

    subroutine clear(self)                      ! free every node: pointers are never freed for you
        class(list_t), intent(inout) :: self
        type(node_t), pointer :: cur, nxt
        cur => self%head
        do while (associated(cur))
            nxt => cur%next
            deallocate (cur)
            cur => nxt
        end do
        self%head => null()
        self%n = 0
    end subroutine clear

    integer function length(self)
        class(list_t), intent(in) :: self
        length = self%n
    end function length
end module int_list

program linked_list
    use int_list
    implicit none
    type(list_t) :: list
    integer :: i
    do i = 1, 6
        call list%push_front(i * i)
    end do
    call list%print_all()
    call list%reverse()
    call list%print_all()
    print '(a, i0)', 'length: ', list%length()
    call list%clear()
    print '(a, i0)', 'after clear: ', list%length()
end program linked_list
```

:::mem push_front links a new node in front of the head
```fortran
allocate (node)
node%value = v
node%next => self%head
self%head => node
```
@ 4 | The new node points to the old first node, then the head points to the new node
stack push_front
  head : node_t_ptr -> #n3 *
  node : node_t_ptr -> #n3
heap
  #n3 : node_t = value=9 | next -> #n2 *
  #n2 : node_t = value=4 | next -> #n1
  #n1 : node_t = value=1 | next -> NULL
:::

**Why not an allocatable component?** An `allocatable` component of the type's own type, `type(node_t), allocatable :: next`, is also allowed (Fortran 2008) and frees itself recursively, which avoids leaks. It suits **trees** that own their children (no sharing, no cycles), but it makes in-place relinking awkward and every copy deep. Pointers are the natural choice when nodes are shared, relinked or form cycles (graphs, doubly linked lists).

:::exercise Remove from a linked list
The module below has a singly linked list with `push_front`. Add a binding `remove_all(self, v)` that deletes **every** node whose value equals `v` (freeing their memory) and returns how many were removed through an `intent(out)` argument `count`, and a binding `to_array(self)` returning the values in order as an integer array. Handle removals at the head, in the middle, at the end, and of consecutive nodes.

```fortran starter
module lists
    implicit none
    private
    public :: list_t

    type :: node_t
        integer :: value
        type(node_t), pointer :: next => null()
    end type node_t

    type :: list_t
        type(node_t), pointer :: head => null()
        integer :: n = 0
    contains
        procedure :: push_front, remove_all, to_array
    end type list_t

contains
    subroutine push_front(self, v)
        class(list_t), intent(inout) :: self
        integer, intent(in) :: v
        type(node_t), pointer :: node
        allocate (node)
        node%value = v
        node%next => self%head
        self%head => node
        self%n = self%n + 1
    end subroutine push_front

    subroutine remove_all(self, v, count)
        class(list_t), intent(inout) :: self
        integer, intent(in) :: v
        integer, intent(out) :: count
        count = 0
        if (v < 0) self%n = 0
    end subroutine remove_all

    function to_array(self) result(a)
        class(list_t), intent(in) :: self
        integer, allocatable :: a(:)
        allocate (a(self%n), source=0)
    end function to_array
end module lists
```

```fortran solution
module lists
    implicit none
    private
    public :: list_t

    type :: node_t
        integer :: value
        type(node_t), pointer :: next => null()
    end type node_t

    type :: list_t
        type(node_t), pointer :: head => null()
        integer :: n = 0
    contains
        procedure :: push_front, remove_all, to_array
    end type list_t

contains
    subroutine push_front(self, v)
        class(list_t), intent(inout) :: self
        integer, intent(in) :: v
        type(node_t), pointer :: node
        allocate (node)
        node%value = v
        node%next => self%head
        self%head => node
        self%n = self%n + 1
    end subroutine push_front

    subroutine remove_all(self, v, count)
        class(list_t), intent(inout) :: self
        integer, intent(in) :: v
        integer, intent(out) :: count
        type(node_t), pointer :: cur, prev, doomed
        count = 0
        prev => null()
        cur => self%head
        do while (associated(cur))
            if (cur%value == v) then
                doomed => cur
                cur => cur%next
                if (associated(prev)) then
                    prev%next => cur                 ! unlink from the middle or end
                else
                    self%head => cur                 ! unlink the head
                end if
                deallocate (doomed)
                count = count + 1
            else
                prev => cur
                cur => cur%next
            end if
        end do
        self%n = self%n - count
    end subroutine remove_all

    function to_array(self) result(a)
        class(list_t), intent(in) :: self
        integer, allocatable :: a(:)
        type(node_t), pointer :: cur
        integer :: i
        allocate (a(self%n))
        cur => self%head
        do i = 1, self%n
            a(i) = cur%value
            cur => cur%next
        end do
    end function to_array
end module lists
```

```fortran tests
program test_lists
    use lists
    use check_mod
    implicit none
    type(list_t) :: l
    integer :: i, k
    integer, parameter :: values(8) = [3, 3, 5, 3, 7, 3, 9, 3]
    do i = size(values), 1, -1
        call l%push_front(values(i))           ! list in the order of values
    end do
    call check_eq('initial order', l%to_array(), values)
    call l%remove_all(3, k)
    call check_eq('removed five 3s', k, 5)
    call check_eq('remaining values', l%to_array(), [5, 7, 9])
    call l%remove_all(4, k)
    call check_eq('nothing to remove', k, 0)
    call l%remove_all(9, k)
    call check_eq('tail removed', l%to_array(), [5, 7])
    call l%remove_all(5, k)
    call l%remove_all(7, k)
    call check_eq('list now empty', size(l%to_array()), 0)
    call check('head is null', .not. associated(l%head))
    call check_done()
end program test_lists
```

**Line by line.** The walk keeps two pointers: `cur`, the node being examined, and `prev`, the last node kept. To delete `cur`, remember it in `doomed`, advance `cur`, re-link (either `prev%next` or, if nothing has been kept yet, `self%head`) and only then deallocate: deallocating first would leave `cur%next` unreadable. `prev` stays put after a deletion, so runs of consecutive matches are handled. `to_array` walks the list once into an allocatable result.
:::

:::exercise A dispatch table of procedure pointers
In a module `calculator`, a type `op_t` has a one-character `symbol` and a **procedure-pointer component** `f` with the abstract interface `binop` (two `real(dp)` arguments, `real(dp)` result). Because the component is called as `table(i)%f(a, b)` with no passed object, declare it with `nopass`. Write:

- `make_table()`: returns an array of four `op_t` for `+`, `-`, `*` and `/`, pointing to four module functions;
- `evaluate(table, symbol, a, b, ok)`: finds the entry with that symbol and returns `f(a, b)`; if no entry matches, or if the operation is `/` with `b == 0`, it sets `ok = .false.` and returns 0.

```fortran starter
module calculator
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, op_t, make_table, evaluate

    abstract interface
        pure real(dp) function binop(a, b)
            import :: dp
            real(dp), intent(in) :: a, b
        end function binop
    end interface

    type :: op_t
        character(len=1) :: symbol = ' '
    end type op_t

contains
    function make_table() result(table)
        type(op_t) :: table(4)
        table%symbol = ['+', '-', '*', '/']
    end function make_table

    real(dp) function evaluate(table, symbol, a, b, ok)
        type(op_t), intent(in) :: table(:)
        character(len=1), intent(in) :: symbol
        real(dp), intent(in) :: a, b
        logical, intent(out) :: ok
        ok = size(table) > 0 .and. symbol /= ' '
        evaluate = a + b
    end function evaluate
end module calculator
```

```fortran solution
module calculator
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: dp, op_t, make_table, evaluate

    abstract interface
        pure real(dp) function binop(a, b)
            import :: dp
            real(dp), intent(in) :: a, b
        end function binop
    end interface

    type :: op_t
        character(len=1) :: symbol = ' '
        procedure(binop), pointer, nopass :: f => null()
    end type op_t

contains
    pure real(dp) function plus(a, b)
        real(dp), intent(in) :: a, b
        plus = a + b
    end function plus
    pure real(dp) function minus(a, b)
        real(dp), intent(in) :: a, b
        minus = a - b
    end function minus
    pure real(dp) function times(a, b)
        real(dp), intent(in) :: a, b
        times = a * b
    end function times
    pure real(dp) function divide(a, b)
        real(dp), intent(in) :: a, b
        divide = a / b
    end function divide

    function make_table() result(table)
        type(op_t) :: table(4)
        table(1) = op_t('+', plus)
        table(2) = op_t('-', minus)
        table(3) = op_t('*', times)
        table(4) = op_t('/', divide)
    end function make_table

    real(dp) function evaluate(table, symbol, a, b, ok)
        type(op_t), intent(in) :: table(:)
        character(len=1), intent(in) :: symbol
        real(dp), intent(in) :: a, b
        logical, intent(out) :: ok
        integer :: i
        evaluate = 0.0_dp
        ok = .false.
        if (symbol == '/' .and. .not. abs(b) > 0.0_dp) return     ! b is zero
        do i = 1, size(table)
            if (table(i)%symbol == symbol .and. associated(table(i)%f)) then
                evaluate = table(i)%f(a, b)
                ok = .true.
                return
            end if
        end do
    end function evaluate
end module calculator
```

```fortran tests
program test_calculator
    use calculator
    use check_mod
    implicit none
    type(op_t) :: t(4)
    logical :: ok
    real(dp) :: r
    t = make_table()
    call check_eq('table has four entries', size(t), 4)
    call check_close('7 + 5', evaluate(t, '+', 7.0_dp, 5.0_dp, ok), 12.0_dp, 0.0_dp)
    call check_close('7 - 5', evaluate(t, '-', 7.0_dp, 5.0_dp, ok), 2.0_dp, 0.0_dp)
    call check_close('7 * 5', evaluate(t, '*', 7.0_dp, 5.0_dp, ok), 35.0_dp, 0.0_dp)
    call check_close('7 / 5', evaluate(t, '/', 7.0_dp, 5.0_dp, ok), 1.4_dp, 1.0e-15_dp)
    call check('7 / 5 ok', ok)
    r = evaluate(t, '/', 1.0_dp, 0.0_dp, ok)
    call check('division by zero is refused', .not. ok)
    r = evaluate(t, '^', 2.0_dp, 3.0_dp, ok)
    call check('unknown operator is refused', .not. ok)
    call check_close('refused result is 0', r, 0.0_dp, 0.0_dp)
    call check_done()
end program test_calculator
```

**Line by line.** `procedure(binop), pointer, nopass :: f` declares a component that can point to any procedure with the `binop` interface; `nopass` says the object isn't passed automatically, so `table(i)%f(a, b)` calls it with just `a` and `b`. The structure constructor `op_t('+', plus)` sets the symbol and points `f` at `plus`. Looking up by symbol and calling through the pointer replaces a `select case` with a table that could be extended at run time. The zero test is written `.not. abs(b) > 0.0_dp` because gfortran's `-Wcompare-reals` warns about any `==` between reals, even this harmless exact comparison with zero.
:::

## 11.6 Trees and recursion

A tree node with pointers to its children is naturally processed with **recursive** procedures: the code mirrors the structure. The module project builds a binary search tree; the key ideas:

- **Insertion** walks left or right by comparing keys until it finds an empty slot.
- **In-order traversal** (left subtree, node, right subtree) visits keys in sorted order.
- **Freeing** must be **post-order** (children first, then the node), or the children become unreachable leaks.
- A tree built from sorted input degenerates into a list (height n), making operations O(n) instead of O(log n); self-balancing trees (AVL, red-black) fix this.

## Challenge questions

**1.** Why does Fortran require the `target` attribute on variables that pointers point to? What would the compiler lose if any variable could be pointed to?

:::answer Answer
Without `target`, the compiler knows that a variable can only be accessed under its own name, so it can keep it in a register, reorder loads and stores, and vectorise loops assuming no overlap with other arrays. If any variable could be the target of a pointer, every write through any pointer might change any variable, forcing the compiler to reload values from memory and forbidding many optimisations. This is the "aliasing problem" that makes C slower than Fortran for array code unless the programmer adds `restrict`. `target` confines possible aliasing to declared variables.
:::

**2.** `subroutine s(p); real, pointer :: p(:)` is called as `call s(x(1:10:2))` where `x` is a plain array. Why is this an error, and how should `s` be written if it only reads the values?

:::answer Answer
A pointer dummy argument requires a pointer actual argument (or, with `intent(in)`, a `target`), and a plain array section is neither. If `s` only reads the values, it shouldn't take a pointer at all: declare `real, intent(in) :: p(:)`, an assumed-shape array, which accepts any array or section, pointer or not. Pointer dummies are only needed when the procedure changes the pointer's association or needs to know it.
:::

**3.** A binary tree is freed with a recursive subroutine that does `deallocate (node)` and then calls itself on `node%left` and `node%right`. What's wrong?

:::answer Answer
After `deallocate (node)`, the components `node%left` and `node%right` no longer exist; reading them is undefined behaviour (often a crash, or freeing garbage). Free in post-order: recurse on the left child, recurse on the right child, then deallocate the node. Alternatively, copy the child pointers into local variables before deallocating.
:::

## Module project: word frequencies with a binary search tree

**Goal.** Read text from standard input, split it into lower-case words, and count each word's occurrences in a binary search tree keyed by the word. Then print the words in alphabetical order with their counts, the ten most frequent words, the number of distinct words and the tree height, and free all nodes.

:::answer Full solution with line-by-line explanation
```fortran
module word_tree
    implicit none
    private
    public :: tree_t

    type :: node_t
        character(len=:), allocatable :: word
        integer :: count = 0
        type(node_t), pointer :: left => null(), right => null()
    end type node_t

    type :: tree_t
        private
        type(node_t), pointer :: root => null()
        integer :: n_distinct = 0
    contains
        procedure :: add, lookup, print_sorted, height, distinct, top, clear
    end type tree_t

contains

    subroutine add(self, word)
        class(tree_t), intent(inout) :: self
        character(len=*), intent(in) :: word
        call insert(self%root, word, self%n_distinct)
    end subroutine add

    recursive subroutine insert(node, word, n_new)
        type(node_t), pointer, intent(inout) :: node
        character(len=*), intent(in) :: word
        integer, intent(inout) :: n_new
        if (.not. associated(node)) then          ! empty slot: create the node here
            allocate (node)
            node%word = word
            node%count = 1
            n_new = n_new + 1
        else if (word < node%word) then
            call insert(node%left, word, n_new)
        else if (word > node%word) then
            call insert(node%right, word, n_new)
        else
            node%count = node%count + 1
        end if
    end subroutine insert

    integer function lookup(self, word)
        class(tree_t), intent(in) :: self
        character(len=*), intent(in) :: word
        type(node_t), pointer :: cur
        lookup = 0
        cur => self%root
        do while (associated(cur))                ! iterative search: no recursion needed
            if (word < cur%word) then
                cur => cur%left
            else if (word > cur%word) then
                cur => cur%right
            else
                lookup = cur%count
                return
            end if
        end do
    end function lookup

    subroutine print_sorted(self, min_count)
        class(tree_t), intent(in) :: self
        integer, intent(in) :: min_count
        call in_order(self%root)
    contains
        recursive subroutine in_order(node)
            type(node_t), pointer, intent(in) :: node
            if (.not. associated(node)) return
            call in_order(node%left)
            if (node%count >= min_count) print '(a15, i5)', node%word, node%count
            call in_order(node%right)
        end subroutine in_order
    end subroutine print_sorted

    integer function height(self)
        class(tree_t), intent(in) :: self
        height = node_height(self%root)
    end function height

    recursive integer function node_height(node) result(h)
        type(node_t), pointer, intent(in) :: node
        if (.not. associated(node)) then
            h = 0
        else
            h = 1 + max(node_height(node%left), node_height(node%right))
        end if
    end function node_height

    integer function distinct(self)
        class(tree_t), intent(in) :: self
        distinct = self%n_distinct
    end function distinct

    !> The k most frequent words (ties broken alphabetically), by one traversal into a small sorted buffer.
    subroutine top(self, k, words, counts, n_found)
        class(tree_t), intent(in) :: self
        integer, intent(in) :: k
        character(len=*), intent(out) :: words(k)
        integer, intent(out) :: counts(k), n_found
        n_found = 0
        counts = 0
        words = ''
        call visit(self%root)
    contains
        recursive subroutine visit(node)
            type(node_t), pointer, intent(in) :: node
            integer :: pos
            if (.not. associated(node)) return
            call visit(node%left)                      ! in order, so equal counts arrive alphabetically
            pos = n_found + 1
            do while (pos > 1)                         ! find the insertion position
                if (counts(pos - 1) >= node%count) exit
                pos = pos - 1
            end do
            if (pos <= k) then
                n_found = min(n_found + 1, k)
                counts(pos + 1:n_found) = counts(pos:n_found - 1)
                words(pos + 1:n_found) = words(pos:n_found - 1)
                counts(pos) = node%count
                words(pos) = node%word
            end if
            call visit(node%right)
        end subroutine visit
    end subroutine top

    subroutine clear(self)
        class(tree_t), intent(inout) :: self
        call free_node(self%root)
        self%n_distinct = 0
    end subroutine clear

    recursive subroutine free_node(node)
        type(node_t), pointer, intent(inout) :: node
        if (.not. associated(node)) return
        call free_node(node%left)                      ! post-order: children first
        call free_node(node%right)
        deallocate (node)                              ! also frees the allocatable word
        node => null()
    end subroutine free_node

end module word_tree

program word_frequencies
    use, intrinsic :: iso_fortran_env, only: input_unit
    use word_tree
    implicit none
    type(tree_t) :: tree
    character(len=1024) :: line
    character(len=15) :: best(10)
    integer :: ios, i, start, code, counts(10), n_top, n_words
    logical :: in_word

    n_words = 0
    do
        read (input_unit, '(a)', iostat=ios) line
        if (ios /= 0) exit
        in_word = .false.
        start = 1
        do i = 1, len_trim(line) + 1                  ! one extra position to close a final word
            code = 0
            if (i <= len_trim(line)) code = iachar(line(i:i))
            if (code >= iachar('A') .and. code <= iachar('Z')) then
                line(i:i) = achar(code + 32)          ! lower-case in place
                code = code + 32
            end if
            if ((code >= iachar('a') .and. code <= iachar('z')) .or. code == iachar("'")) then
                if (.not. in_word) start = i
                in_word = .true.
            else if (in_word) then
                call tree%add(line(start:i - 1))
                n_words = n_words + 1
                in_word = .false.
            end if
        end do
    end do

    print '(a)', 'words occurring at least 3 times, alphabetically:'
    call tree%print_sorted(3)
    call tree%top(10, best, counts, n_top)
    print '(/, a)', 'ten most frequent:'
    do i = 1, n_top
        print '(i3, 2x, a15, i5)', i, best(i), counts(i)
    end do
    print '(/, a, i0, a, i0, a, i0)', 'total words: ', n_words, ', distinct: ', tree%distinct(), &
          ', tree height: ', tree%height()
    print '(a, i0)', 'occurrences of "the": ', tree%lookup('the')
    call tree%clear()
    print '(a, i0)', 'after clear, distinct = ', tree%distinct()
end program word_frequencies
```

```stdin
The particle moves in the field. The field acts on the particle, and the particle
responds to the field: a charged particle in a magnetic field moves on a circle,
while in an electric field it accelerates along the field. If the fields are crossed,
the particle drifts; the drift does not depend on the charge of the particle.
```

**Nodes.** Each node owns its word as a deferred-length allocatable component (exactly the length of the word) and has pointer children. All pointers start as `null()`.

**Insertion.** `insert` takes the pointer itself (`type(node_t), pointer, intent(inout) :: node`), so when it reaches an empty slot it can `allocate (node)`, which creates the node *in that slot* of the parent: no special case for the root. Fortran string comparison gives alphabetical order (after lower-casing).

**Traversals.** `print_sorted` uses an internal recursive procedure, which can see `min_count` from its host. `top` makes one in-order pass and maintains the k best counts in a small array kept sorted by insertion, like the insertion sort of Module 5; because in-order traversal visits words alphabetically and insertion stops before equal counts, ties end up in alphabetical order.

**Cleanup.** `free_node` is post-order: both children are freed before the node itself. Deallocating a node also deallocates its allocatable `word` component automatically. After `clear`, the tree is empty and reusable.

**Parsing.** The program lower-cases letters in place, treats letters and apostrophes as word characters and everything else as separators, and closes a word at the end of each line by running the scan one position past the end.

**Extensions.** Make the tree self-balancing (AVL rotations) and compare heights on a sorted word list; store the line numbers where each word occurs in a linked list hanging from each node (a concordance); replace the tree with a hash table (Module 12) and compare speed on a large text.
:::
