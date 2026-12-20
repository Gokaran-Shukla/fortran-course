---
title: Characters and Strings
part: Part II · Modern Fortran
focus: ★★☆ Important
time: 7 h
summary: Fixed-length character variables, blank padding and silent truncation; len, len_trim, trim, adjustl and adjustr; concatenation and substrings; comparing strings; deferred-length allocatable strings that grow automatically; searching with index, scan and verify; character codes with achar and iachar; converting between numbers and text with internal I/O and iostat; arrays of strings and tokenising; Unicode in brief. Project: a parser for "key = value" input files with sections, comments, typed lookups and clear error messages.
---

Scientific programs spend most of their time on numbers, but they read input files, build file names, parse options and write reports, and that's all text. Fortran's original strings are **fixed-length** and blank-padded, which is simple but surprising; modern Fortran adds **deferred-length** strings that behave like strings in other languages. This module covers both, plus the conversions between text and numbers that every input reader needs.

## 7.1 Fixed-length strings

```fortran warn
program fixed_length
    implicit none
    character(len=10) :: name
    character(len=3) :: short
    character(len=*), parameter :: greeting = 'Hello'    ! len=* on a constant: length from the value (5)

    name = 'Fortran'                  ! shorter value: padded with blanks to 10 characters
    print '(3a)', '[', name, ']'
    print '(a, i0, a, i0)', 'len = ', len(name), ', len_trim = ', len_trim(name)
    print '(3a)', '[', trim(name), ']'
    short = 'Fortran'                 ! longer value: silently truncated to 'For'
    print '(3a)', '[', short, ']'
    print '(4a)', greeting, ', ', trim(name), '!'
    print '(3a)', '[', adjustr(name), ']'            ! move the blanks to the front
    print '(a, 2a)', 'substring name(2:4) = ', name(2:4), ' and first letter ', name(1:1)
end program fixed_length
```

The rules of fixed-length strings:

- Assigning a shorter value **pads with blanks**; assigning a longer one **truncates** without any error at run time. (gfortran can warn at compile time only when it sees a constant being truncated, as here with `-Wcharacter-truncation`, part of `-Wall`; a run-time value is truncated without a word.)
- `len` is the declared length; `len_trim` the length without trailing blanks; `trim` returns the string without trailing blanks. Use `trim` whenever you print or concatenate a fixed-length string.
- `//` concatenates. **Substrings** `s(i:j)` select characters `i` to `j` and can be assigned to.
- A dummy argument `character(len=*)` takes its length from the actual argument; `character(*)` is the same.

## 7.2 Comparing strings

`==`, `/=`, `<`, … compare strings character by character, after **padding the shorter one with blanks**, so `'abc' == 'abc   '` is **true**. Usually that's what you want with fixed-length variables. The order follows the processor's character codes (ASCII in practice); `lge`, `lgt`, `lle`, `llt` are guaranteed to use ASCII order everywhere.

```fortran
program compare
    implicit none
    character(len=8) :: a = 'apple'
    print *, 'a == "apple"      :', a == 'apple'           ! true: trailing blanks are ignored
    print *, '"Zebra" < "apple" :', 'Zebra' < 'apple'      ! true: in ASCII, upper case comes first
    print *, 'llt("b", "a")     :', llt('b', 'a')
    print *, 'iachar("A"), iachar("a"):', iachar('A'), iachar('a')
    print *, 'achar(65 + 25)    : ', achar(65 + 25)
end program compare
```

## 7.3 Deferred-length allocatable strings

`character(len=:), allocatable :: s` has a length that is set by assignment and changes automatically, with no padding and no truncation:

```fortran
program deferred_length
    implicit none
    character(len=:), allocatable :: path, line
    integer :: i

    path = '/home/user'                  ! length 10
    path = path // '/runs/' // 'case_07' // '.dat'
    print '(a, a, a, i0)', 'path = ', path, ', length ', len(path)

    line = ''
    do i = 1, 5
        line = line // repeat('=', i) // ' '      ! grows on every assignment
    end do
    print '(a)', line
    print '(a, i0)', 'length = ', len(line)
end program deferred_length
```

:::mem A deferred-length string is reallocated as it grows
```fortran
character(len=:), allocatable :: path
path = '/home'
path = path // '/runs'
```
@ 1 | Declared: no storage and no length yet
stack main
  path : character(:) -> NULL
@ 2 | Assignment allocates exactly 5 characters
stack main
  path : character(:) -> #s1 *
heap
  #s1 : character(5) = '/home' *
@ 3 | The longer result gets a new allocation of 10 characters; the old one is freed
stack main
  path : character(:) -> #s2 *
heap
  #s1 (freed) : character(5) = '/home'
  #s2 : character(10) = '/home/runs' *
:::

Use deferred-length strings for anything built at run time (file names, messages, lines read from files). Use fixed-length strings where a fixed field is natural (column-formatted output, arrays of equal-length labels, C interoperability).

:::quiz single
After `character(len=5) :: c` and `c = 'temperature'`, what does `print '(3a)', '[', c, ']'` show?
- [ ] `[temperature]`
- [x] `[tempe]`
- [ ] `[ture]`
- [ ] A run-time error
> A fixed-length variable keeps its declared length: the value is truncated to 5 characters, silently at run time. A deferred-length allocatable string would take the full value.
:::

## 7.4 Searching and transforming

| Intrinsic | Result |
|---|---|
| `index(s, sub)` | position of the first occurrence of `sub` in `s` (0 if absent); `back=.true.` for the last |
| `scan(s, set)` | position of the first character of `s` that is in `set` |
| `verify(s, set)` | position of the first character of `s` that is **not** in `set` (0 if all are) |
| `repeat(s, n)` | `s` repeated n times |
| `adjustl(s)`, `adjustr(s)` | move leading / trailing blanks to the other end |
| `achar(i)`, `iachar(c)` | ASCII code to character and back |
| `new_line('a')` | the newline character |

```fortran
module text_utils
    implicit none
contains
    elemental function to_upper(s) result(u)        ! elemental works on strings too
        character(len=*), intent(in) :: s
        character(len=len(s)) :: u
        integer :: i, code
        u = s
        do i = 1, len(s)
            code = iachar(s(i:i))
            if (code >= iachar('a') .and. code <= iachar('z')) u(i:i) = achar(code - 32)
        end do
    end function to_upper
end module text_utils

program searching
    use text_utils
    implicit none
    character(len=*), parameter :: file = 'results/run_042/energy.dat'
    integer :: slash, dot

    slash = index(file, '/', back=.true.)
    dot = index(file, '.', back=.true.)
    print '(2a)', 'directory: ', file(:slash - 1)
    print '(2a)', 'base name: ', file(slash + 1:dot - 1)
    print '(2a)', 'extension: ', file(dot + 1:)
    print '(a, i0)', 'first digit at position ', scan(file, '0123456789')
    print '(a, i0)', '"42" is all digits? verify returns ', verify('42', '0123456789')
    print '(2a)', 'upper case: ', to_upper(file)
end program searching
```

The result length `len=len(s)` makes `to_upper` return a string of the same length as its argument (a declaration that depends on a dummy argument, like the automatic arrays of Module 6).

## 7.5 Numbers to text and back: internal I/O

`write` and `read` can target a **character variable** instead of a file; this is called **internal I/O** and is how Fortran converts numbers to text and text to numbers:

```fortran
program internal_io
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    character(len=32) :: buffer
    character(len=:), allocatable :: file_name
    real(dp) :: x
    integer :: step, ios

    step = 7
    write (buffer, '(a, i4.4, a)') 'snapshot_', step, '.xyz'      ! i4.4: at least 4 digits, zero-padded
    file_name = trim(buffer)
    print '(a)', file_name

    buffer = '  6.02214076e23 '
    read (buffer, *) x                                              ! text -> number
    print '(a, es15.8)', 'parsed: ', x

    buffer = '3.14abc'
    read (buffer, *, iostat=ios) x                                  ! bad input: no crash, ios /= 0
    if (ios /= 0) print '(3a, i0)', 'could not parse "', trim(buffer), '", iostat = ', ios
end program internal_io
```

**Always use `iostat=`** when parsing text that a person or another program produced: without it, a malformed value stops the whole program with a run-time error. With it, you can report the problem with context (which file, which line, which key) and decide what to do.

:::exercise Number formatting and parsing
In a module `strconv`, write:

- `int_to_str(n)`: a deferred-length string with the integer and no blanks (use `write` with format `(i0)` into a buffer, then `trim`);
- `real_to_str(x, decimals)`: `x` formatted with exactly `decimals` digits after the point and no leading blanks (build the format string at run time, e.g. `'(f0.3)'`);
- `subroutine parse_real(text, value, ok)`: reads a real from `text`; `ok` is `.false.` (and `value` is 0) if it can't be parsed **or** if the text is blank.

```fortran starter
module strconv
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    function int_to_str(n) result(s)
        integer, intent(in) :: n
        character(len=:), allocatable :: s
        s = 'n'
        if (n < 0) s = '-'
    end function int_to_str

    function real_to_str(x, decimals) result(s)
        real(dp), intent(in) :: x
        integer, intent(in) :: decimals
        character(len=:), allocatable :: s
        s = 'x'
        if (x < 0 .or. decimals < 0) s = '-'
    end function real_to_str

    subroutine parse_real(text, value, ok)
        character(len=*), intent(in) :: text
        real(dp), intent(out) :: value
        logical, intent(out) :: ok
        value = len(text)
        ok = .true.
    end subroutine parse_real
end module strconv
```

```fortran solution
module strconv
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    function int_to_str(n) result(s)
        integer, intent(in) :: n
        character(len=:), allocatable :: s
        character(len=24) :: buf
        write (buf, '(i0)') n
        s = trim(buf)
    end function int_to_str

    function real_to_str(x, decimals) result(s)
        real(dp), intent(in) :: x
        integer, intent(in) :: decimals
        character(len=:), allocatable :: s
        character(len=64) :: buf
        character(len=16) :: fmt
        write (fmt, '(a, i0, a)') '(f0.', decimals, ')'
        write (buf, fmt) x
        s = trim(adjustl(buf))
        if (s(1:1) == '.') s = '0' // s                 ! f0.d omits the leading zero of 0.5
        if (len(s) > 1) then
            if (s(1:2) == '-.') s = '-0' // s(2:)
        end if
    end function real_to_str

    subroutine parse_real(text, value, ok)
        character(len=*), intent(in) :: text
        real(dp), intent(out) :: value
        logical, intent(out) :: ok
        integer :: ios
        value = 0.0_dp
        ok = .false.
        if (len_trim(text) == 0) return
        read (text, *, iostat=ios) value
        if (ios == 0) then
            ok = .true.
        else
            value = 0.0_dp
        end if
    end subroutine parse_real
end module strconv
```

```fortran tests
program test_strconv
    use strconv
    use check_mod
    implicit none
    real(dp) :: v
    logical :: ok
    call check_eq('int_to_str(42)', int_to_str(42), '42')
    call check_eq('int_to_str(-7)', int_to_str(-7), '-7')
    call check_eq('int_to_str(0)', int_to_str(0), '0')
    call check_eq('real_to_str(pi, 3)', real_to_str(acos(-1.0_dp), 3), '3.142')
    call check_eq('real_to_str(0.5, 2) has a leading zero', real_to_str(0.5_dp, 2), '0.50')
    call check_eq('real_to_str(-0.26, 1)', real_to_str(-0.26_dp, 1), '-0.3')
    call parse_real('  2.5e3 ', v, ok)
    call check('parse "2.5e3" ok', ok)
    call check_close('parse value', v, 2500.0_dp, 1.0e-9_dp)
    call parse_real('abc', v, ok)
    call check('"abc" is rejected', .not. ok)
    call parse_real('   ', v, ok)
    call check('blank is rejected', .not. ok)
    call check_done()
end program test_strconv
```

**Line by line.** `int_to_str` writes into a fixed buffer with `i0` (minimal width), then `trim` produces a deferred-length result of exactly the right length. `real_to_str` builds its *format* at run time: formats are just character strings, so `'(f0.' // decimals // ')'` works once the number is converted (here with another internal write). The `f0.d` edit descriptor omits the leading zero of numbers below 1 in magnitude (`.50`), a quirk the function repairs; the nested `if` checks the length before looking at `s(1:2)`, because Fortran doesn't short-circuit. In `parse_real`, a list-directed `read` of a blank string would wait for more input (end of record → error); testing `len_trim` first gives a clean answer.
:::

## 7.6 Arrays of strings and tokenising

An array of fixed-length strings has elements of equal length; that's the simplest way to store a list of words. (A list of strings of different lengths needs a derived type with a deferred-length component, Module 9.)

```fortran
module tokenise
    implicit none
contains
    !> Split line at any of the delimiter characters; return up to size(words) tokens.
    subroutine split(line, delimiters, words, n)
        character(len=*), intent(in) :: line, delimiters
        character(len=*), intent(out) :: words(:)
        integer, intent(out) :: n
        integer :: start, stop_
        n = 0
        start = 1
        do while (start <= len(line) .and. n < size(words))
            if (verify(line(start:), delimiters) == 0) exit          ! only delimiters left
            start = start + verify(line(start:), delimiters) - 1      ! skip leading delimiters
            stop_ = scan(line(start:), delimiters)                     ! next delimiter
            if (stop_ == 0) then
                stop_ = len(line) + 1
            else
                stop_ = start + stop_ - 1
            end if
            n = n + 1
            words(n) = line(start:stop_ - 1)
            start = stop_ + 1
        end do
    end subroutine split
end module tokenise

program words_demo
    use tokenise
    implicit none
    character(len=16) :: words(10)
    integer :: n, i
    call split('  ATOM 1  C   0.000,1.402 , -0.711  ', ' ,', words, n)
    print '(a, i0, a)', 'found ', n, ' tokens:'
    do i = 1, n
        print '(i3, 3a)', i, ' [', trim(words(i)), ']'
    end do
end program words_demo
```

`verify` and `scan` do the work: `verify(rest, delims)` finds the first character that is not a delimiter (the start of the next token), `scan(rest, delims)` the first delimiter after it (its end). Several delimiters in a row are treated as one, which suits whitespace-separated data.

:::exercise Clean a word and test palindromes
In a module `words`, write a pure function `letters_lower(s)` returning a deferred-length string with only the letters of `s`, converted to lower case (so `'A man, a plan!'` becomes `'amanaplan'`), and a pure logical function `is_palindrome(s)` that applies `letters_lower` and checks whether the result reads the same backwards. An empty cleaned string counts as a palindrome.

```fortran starter
module words
    implicit none
contains
    pure function letters_lower(s) result(t)
        character(len=*), intent(in) :: s
        character(len=:), allocatable :: t
        t = s
    end function letters_lower

    pure logical function is_palindrome(s)
        character(len=*), intent(in) :: s
        is_palindrome = len(s) > 100
    end function is_palindrome
end module words
```

```fortran solution
module words
    implicit none
contains
    pure function letters_lower(s) result(t)
        character(len=*), intent(in) :: s
        character(len=:), allocatable :: t
        integer :: i, code
        t = ''
        do i = 1, len(s)
            code = iachar(s(i:i))
            if (code >= iachar('A') .and. code <= iachar('Z')) then
                t = t // achar(code + 32)
            else if (code >= iachar('a') .and. code <= iachar('z')) then
                t = t // s(i:i)
            end if
        end do
    end function letters_lower

    pure logical function is_palindrome(s)
        character(len=*), intent(in) :: s
        character(len=:), allocatable :: t
        integer :: i, n
        t = letters_lower(s)
        n = len(t)
        is_palindrome = .true.
        do i = 1, n / 2
            if (t(i:i) /= t(n - i + 1:n - i + 1)) then
                is_palindrome = .false.
                return
            end if
        end do
    end function is_palindrome
end module words
```

```fortran tests
program test_words
    use words
    use check_mod
    implicit none
    call check_eq('letters only, lower case', letters_lower('A man, a plan!'), 'amanaplan')
    call check_eq('digits removed', letters_lower('R2-D2'), 'rd')
    call check('classic palindrome', is_palindrome('A man, a plan, a canal: Panama'))
    call check('single letter', is_palindrome('x'))
    call check('empty after cleaning', is_palindrome('?!'))
    call check('not a palindrome', .not. is_palindrome('Fortran'))
    call check_done()
end program test_words
```

**Line by line.** `letters_lower` builds its result by repeated concatenation onto a deferred-length string, reallocating each time: simple and fine for short strings. In ASCII, lower-case letters are exactly 32 codes after their capitals, hence `achar(code + 32)`. `is_palindrome` compares the `i`-th character with the `i`-th from the end for the first half only; a single-character substring is written `t(i:i)`.
:::

## 7.7 Unicode in brief

A default `character` is one byte. UTF-8 text (the norm for files today) can be stored in it byte by byte; reading and writing it works, but `len` counts **bytes**, not characters, and substrings may cut a multi-byte character in half. For true character-level processing, compilers that support it provide `selected_char_kind('ISO_10646')` (UCS-4, 4 bytes per character) and the `encoding='UTF-8'` option on `open`. In scientific codes, keeping identifiers and keywords ASCII and passing Unicode text through untouched is usually enough.

:::quiz multi
Which statements about Fortran strings are true?
- [x] `'abc' == 'abc  '` is true
- [ ] `len('abc  ')` is 3
- [x] `trim` removes trailing blanks but not leading ones
- [x] A deferred-length allocatable string changes length when you assign to it
- [ ] Reading a number from a string with an invalid format always stops the program
> Comparison pads with blanks; `len` counts the trailing blanks (5); `adjustl` deals with leading blanks; and `read` with `iostat=` reports errors instead of stopping.
:::

## Challenge questions

**1.** A program builds a file name with `character(len=20) :: fname` and `fname = 'output_' // label // '.dat'`, then calls `open(file=fname)`. Sometimes it writes to `output_temperat` with no extension. Why?

:::answer Answer
The concatenated value is longer than 20 characters, so assignment silently truncates it. With a long `label` the `.dat` (and part of the label) is lost. Fixes: use `character(len=:), allocatable :: fname`, which takes exactly the needed length; or make the buffer generously long and check `len_trim` against `len` to detect overflow. Also `trim(label)` if `label` is fixed-length, otherwise its trailing blanks end up inside the file name.
:::

**2.** Why should parsing code use `read (text, *, iostat=ios)` rather than a plain `read (text, *)`?

:::answer Answer
Without `iostat`, any conversion error (a typo like `1.0e-3x`, a word where a number belongs, an empty field) is a fatal run-time error with a generic message, which kills a long job and doesn't say which input line or key was wrong. With `iostat` (and `iomsg=` for the message), the program keeps control, can report the file, line number and key, try alternatives or apply defaults, and stop gracefully with `error stop` and a useful message.
:::

**3.** How can a Fortran program keep a list of names of very different lengths without wasting memory on padding?

:::answer Answer
Wrap a deferred-length string in a derived type, `type :: string_t; character(len=:), allocatable :: s; end type`, and use an array of that type: each element allocates exactly its own length (Module 9). Alternatively, store all names concatenated in one long string with an integer array of start offsets. Fixed-length string arrays are simpler but pad every element to the longest name.
:::

## Module project: a "key = value" input-file parser

**Goal.** Most simulation codes read an input deck like this:

```text
# run parameters
[system]
n_atoms     = 864
temperature = 1.2      # reduced units
[run]
dt = 0.005
steps = 20000
output = traj.xyz
```

Write a module `config` that reads such a file (here from standard input):

- ignore blank lines and everything after `#`;
- track `[section]` headers and store each entry as `section.key`, lower-cased;
- report malformed lines with their line number;
- provide typed lookups `get_real`, `get_int` and `get_string`, with an optional default, that stop with a clear message when a required key is missing or has the wrong type.

:::answer Full solution with line-by-line explanation
```fortran
module config
    use, intrinsic :: iso_fortran_env, only: dp => real64, input_unit
    implicit none
    private
    public :: dp, entry_t, read_config, get_real, get_int, get_string

    type :: entry_t
        character(len=:), allocatable :: key, value
    end type entry_t

contains

    pure function lower(s) result(t)
        character(len=*), intent(in) :: s
        character(len=len(s)) :: t
        integer :: i, c
        t = s
        do i = 1, len(s)
            c = iachar(s(i:i))
            if (c >= iachar('A') .and. c <= iachar('Z')) t(i:i) = achar(c + 32)
        end do
    end function lower

    subroutine read_config(entries, n)
        type(entry_t), allocatable, intent(inout) :: entries(:)
        integer, intent(out) :: n
        character(len=512) :: raw
        character(len=:), allocatable :: line, section
        type(entry_t), allocatable :: tmp(:)
        integer :: ios, line_no, hash, eq

        if (allocated(entries)) deallocate (entries)
        allocate (entries(8))
        n = 0
        section = ''
        line_no = 0
        do
            read (input_unit, '(a)', iostat=ios) raw
            if (ios /= 0) exit
            line_no = line_no + 1
            hash = index(raw, '#')
            if (hash > 0) raw(hash:) = ' '                   ! strip the comment
            line = trim(adjustl(raw))
            if (len(line) == 0) cycle

            if (line(1:1) == '[') then                       ! a section header
                if (line(len(line):len(line)) /= ']') then
                    print '(a, i0, 2a)', 'line ', line_no, ': unclosed section header: ', line
                    cycle
                end if
                section = lower(trim(adjustl(line(2:len(line) - 1))))
                cycle
            end if

            eq = index(line, '=')
            if (eq <= 1) then
                print '(a, i0, 2a)', 'line ', line_no, ': expected key = value, got: ', line
                cycle
            end if
            if (n == size(entries)) then
                allocate (tmp(2 * n))
                tmp(1:n) = entries(1:n)
                call move_alloc(tmp, entries)
            end if
            n = n + 1
            entries(n)%key = lower(trim(line(1:eq - 1)))
            if (len(section) > 0) entries(n)%key = section // '.' // entries(n)%key
            entries(n)%value = trim(adjustl(line(eq + 1:)))
        end do
    end subroutine read_config

    function find(entries, n, key) result(pos)
        type(entry_t), intent(in) :: entries(:)
        integer, intent(in) :: n
        character(len=*), intent(in) :: key
        integer :: pos, i
        pos = 0
        do i = n, 1, -1                       ! search backwards: a repeated key keeps its last value
            if (entries(i)%key == lower(key)) then
                pos = i
                return
            end if
        end do
    end function find

    function get_string(entries, n, key, default) result(v)
        type(entry_t), intent(in) :: entries(:)
        integer, intent(in) :: n
        character(len=*), intent(in) :: key
        character(len=*), intent(in), optional :: default
        character(len=:), allocatable :: v
        integer :: pos
        pos = find(entries, n, key)
        if (pos > 0) then
            v = entries(pos)%value
        else if (present(default)) then
            v = default
        else
            error stop 'missing required key: ' // key
        end if
    end function get_string

    function get_real(entries, n, key, default) result(v)
        type(entry_t), intent(in) :: entries(:)
        integer, intent(in) :: n
        character(len=*), intent(in) :: key
        real(dp), intent(in), optional :: default
        real(dp) :: v
        integer :: pos, ios
        pos = find(entries, n, key)
        if (pos == 0) then
            if (.not. present(default)) error stop 'missing required key: ' // key
            v = default
            return
        end if
        read (entries(pos)%value, *, iostat=ios) v
        if (ios /= 0) error stop 'key ' // key // ': not a real number: ' // entries(pos)%value
    end function get_real

    function get_int(entries, n, key, default) result(v)
        type(entry_t), intent(in) :: entries(:)
        integer, intent(in) :: n
        character(len=*), intent(in) :: key
        integer, intent(in), optional :: default
        integer :: v, pos, ios
        pos = find(entries, n, key)
        if (pos == 0) then
            if (.not. present(default)) error stop 'missing required key: ' // key
            v = default
            return
        end if
        if (verify(entries(pos)%value, '+-0123456789') /= 0) &
            error stop 'key ' // key // ': not an integer: ' // entries(pos)%value
        read (entries(pos)%value, *, iostat=ios) v
        if (ios /= 0) error stop 'key ' // key // ': integer out of range: ' // entries(pos)%value
    end function get_int

end module config

program read_input_deck
    use config
    implicit none
    type(entry_t), allocatable :: cfg(:)
    integer :: n, i

    call read_config(cfg, n)
    print '(a, i0, a)', 'read ', n, ' entries:'
    do i = 1, n
        print '(4a)', '  ', cfg(i)%key, ' = ', cfg(i)%value
    end do

    print '(/, a, i0)', 'atoms:        ', get_int(cfg, n, 'system.n_atoms')
    print '(a, f0.3)', 'temperature:  ', get_real(cfg, n, 'System.Temperature')    ! keys are case-insensitive
    print '(a, f6.4)', 'time step:    ', get_real(cfg, n, 'run.dt')
    print '(a, i0)', 'steps:        ', get_int(cfg, n, 'run.steps')
    print '(2a)', 'output file:  ', get_string(cfg, n, 'run.output')
    print '(a, f0.2, a)', 'cutoff:       ', get_real(cfg, n, 'system.cutoff', default=2.5_dp), ' (default)'
end program read_input_deck
```

```stdin
# run parameters
[system]
n_atoms     = 864
Temperature = 1.2      # reduced units
this line is broken
[run]
dt = 0.005
steps = 20000
output = traj.xyz
```

**Storing entries.** `entry_t` holds two deferred-length strings, so every key and value takes exactly its own length (a preview of derived types, Module 9). The entries array grows by doubling with `move_alloc`, as in Module 6.

**Reading lines.** `read (input_unit, '(a)', iostat=ios) raw` reads a whole line into a long buffer; `ios /= 0` at end of file ends the loop. Blanking everything from `#` onwards removes comments; `trim(adjustl(…))` strips the remaining spaces on both sides into a deferred-length `line`.

**Sections and entries.** A line starting with `[` must end with `]`; its contents become the current section. Other lines must contain `=` after at least one character; anything else is reported with its line number and skipped (the program could equally stop with `error stop`; for input files, reporting all problems at once is friendlier). Keys are lower-cased and prefixed with the section, so `[system] Temperature` becomes `system.temperature`.

**Typed lookups.** `find` searches backwards, so if a key appears twice, the later value wins, a common convention. `get_real` and `get_int` convert with internal `read` and `iostat`; `get_int` first uses `verify` to reject values like `2.5` that list-directed input would otherwise quietly truncate or reject inconsistently between compilers. Missing keys either return the `default` or stop with a message naming the key, which is what a user needs to fix the file.

**Extensions.** Support quoted string values containing `#` or `=`; add `get_logical` accepting `true/false/yes/no`; add array values (`masses = 1.0 12.0 16.0`) parsed with the `split` routine of section 7.6; report unknown keys (typos such as `temprature`) by checking every entry against a list of accepted keys.
:::
