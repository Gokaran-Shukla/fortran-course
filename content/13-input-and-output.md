---
title: Input and Output
part: Part III · I/O and Numerical Methods
focus: ★★★ Core
time: 8 h
summary: Units, open and close with newunit, and the connection properties (status, action, position, access, form); formatted output with the full set of edit descriptors and repeat groups; list-directed and namelist I/O; reading with iostat, iomsg and end-of-file handling; non-advancing I/O; inquire; unformatted sequential, direct and stream access for binary data, record markers and portability; writing CSV and reading tables of unknown length. Project: a simulation checkpoint system that writes and reads back a binary restart file with a header, verifies it, and exports a CSV summary.
---

A simulation is only as useful as the data it reads and writes. Fortran's I/O model is older than most file formats in use today, which shows in its vocabulary (units, records), but it's capable: precise control of text formats, fast binary I/O, and self-describing namelist input. This module covers what you need to read input decks, write results, and save and restore the state of a long run.

## 13.1 Units and open

All I/O goes through a **unit**, an integer naming a connection to a file or device. Units 5 and 6 (more portably, `input_unit` and `output_unit` from `iso_fortran_env`) are standard input and output; `*` means the default unit. Open files with `newunit=`, which picks a free unit number for you:

```fortran
program open_write_read
    implicit none
    integer :: u, ios, i, n
    real :: x, total
    character(len=200) :: msg

    open (newunit=u, file='squares.txt', status='replace', action='write', iostat=ios, iomsg=msg)
    if (ios /= 0) error stop 'cannot open squares.txt: ' // trim(msg)
    do i = 1, 5
        write (u, '(i3, f8.2)') i, real(i)**2
    end do
    close (u)

    open (newunit=u, file='squares.txt', status='old', action='read')
    total = 0.0
    n = 0
    do
        read (u, *, iostat=ios) i, x
        if (ios /= 0) exit                 ! iostat < 0: end of file; > 0: an error
        total = total + x
        n = n + 1
    end do
    close (u, status='delete')             ! remove the file when closing
    print '(a, i0, a, f0.1)', 'read ', n, ' lines, sum of squares = ', total
end program open_write_read
```

The main `open` specifiers:

| Specifier | Values | Meaning |
|---|---|---|
| `status` | `'old'`, `'new'`, `'replace'`, `'scratch'`, `'unknown'` | must exist / must not exist / overwrite / temporary file deleted at close / either |
| `action` | `'read'`, `'write'`, `'readwrite'` | what you intend to do (declare it: it catches mistakes and allows read-only files) |
| `position` | `'asis'`, `'rewind'`, `'append'` | where to start; `'append'` adds to the end |
| `form` | `'formatted'`, `'unformatted'` | text or binary |
| `access` | `'sequential'`, `'direct'`, `'stream'` | record by record / random records of fixed length / a byte stream |
| `iostat`, `iomsg` | integer, character | report errors instead of stopping |

**Always check `iostat` on `open` and on `read`.** `is_iostat_end(ios)` and `is_iostat_eor(ios)` test for end of file and end of record portably.

## 13.2 Formats

A **format** is a string of **edit descriptors**, written in the I/O statement, in a character variable, or in a labelled `format` statement (older style):

| Descriptor | Use | Example | Output for 3.14159 / 42 |
|---|---|---|---|
| `Iw`, `Iw.m`, `I0` | integer, width w, at least m digits, minimal width | `i5`, `i5.3`, `i0` | `   42`, `  042`, `42` |
| `Fw.d`, `F0.d` | fixed point, d decimals | `f8.3` | `   3.142` |
| `Ew.d`, `ESw.d`, `ENw.d` | exponent / scientific / engineering | `es12.4` | `  3.1416E+00` |
| `Gw.d`, `G0` | general: F or E depending on magnitude | `g0` | `3.14159012` |
| `Aw`, `A` | character | `a` | |
| `Lw` | logical | `l2` | ` T` |
| `Bw`, `Ow`, `Zw` | binary, octal, hexadecimal integers | `z8` | `      2A` |
| `nX`, `Tn`, `TRn`, `/` | skip n spaces, tab to column n, move right, new line | | |
| `:` | stop here if no more data | | |
| `r(…)`, `*(…)` | repeat a group r times / as often as needed | `3(f8.3)`, `*(i0, :, ',')` | |

If a value doesn't fit its width, the field is filled with **asterisks** (`****`). That's Fortran's way of telling you the format is too narrow; `i0`, `f0.d` and `g0` adjust to the value.

```fortran
program formats
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp) :: x = 1234.5678_dp, tiny_ = 6.62607015e-34_dp
    integer :: n = 255
    character(len=40) :: fmt

    print '(a, f10.3, "|")', 'f10.3   ', x
    print '(a, es12.4, "|")', 'es12.4  ', x
    print '(a, en12.3, "|")', 'en12.3  ', x
    print '(a, g0, "|")', 'g0      ', x
    print '(a, f5.1, "|")', 'f5.1    ', x                   ! too narrow: asterisks
    print '(a, es12.4, "|")', 'es12.4  ', tiny_
    print '(a, i0, 1x, b0, 1x, o0, 1x, z0)', 'i b o z  ', n, n, n, n
    print '(a, 3(i3, :, ","))', 'groups  ', 1, 2, 3              ! the colon stops before a trailing comma
    print '(a, t20, a)', 'tab to 20', '<- here'
    write (fmt, '(a, i0, a)') '(a, ', 3, '(f6.2))'               ! build a format at run time
    print fmt, 'runtime ', 1.0_dp, 2.0_dp, 3.0_dp
end program formats
```

**List-directed** I/O (`print *`, `read (u, *)`) chooses the format itself. It's ideal for reading: values may be separated by blanks, commas or new lines, and a `/` ends the input early. For output, its layout is compiler-dependent, so use explicit formats for anything a program or person will parse.

## 13.3 Namelist

A **namelist** groups variables so they can be read and written by name, a simple, self-describing input format built into the language:

```fortran
program namelist_demo
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer :: n_steps = 1000, u, ios
    real(dp) :: dt = 0.01_dp, temperature = 300.0_dp
    logical :: verbose = .false.
    character(len=32) :: output = 'run.dat'
    real(dp) :: box(3) = 10.0_dp
    character(len=200) :: msg
    namelist /run_params/ n_steps, dt, temperature, verbose, output, box

    open (newunit=u, status='scratch', action='readwrite')          ! write a sample input file
    write (u, '(a)') '&run_params'
    write (u, '(a)') '  n_steps = 5000, dt = 0.002   ! comments are allowed'
    write (u, '(a)') "  output = 'argon.xyz'"
    write (u, '(a)') '  box(3) = 25.0'
    write (u, '(a)') '/'
    rewind (u)

    read (u, nml=run_params, iostat=ios, iomsg=msg)                  ! unlisted variables keep defaults
    if (ios /= 0) error stop 'namelist error: ' // trim(msg)
    close (u)
    write (*, nml=run_params)                                         ! echo all values, for the log
end program namelist_demo
```

Namelist input may list variables in any order, omit any of them (they keep their current values), and set single array elements. Misspelled names are errors, with a message naming the variable. Many codes (VASP's INCAR is not one, but Quantum ESPRESSO's input is) are built around namelists. Echoing the namelist at start-up records every parameter in the output, which makes runs reproducible.

:::quiz multi
Which statements about reading with `read (u, *, iostat=ios) x` are correct?
- [x] A negative `ios` means the end of the file was reached
- [x] A positive `ios` means an error such as a value that can't be converted
- [ ] Without `iostat=`, reaching the end of the file sets x to 0
- [x] `is_iostat_end(ios)` is a portable way to test for end of file
- [ ] List-directed input requires values to be separated by commas
> Without `iostat=` (or `end=`), end of file is a fatal run-time error. List-directed input accepts blanks, commas or new lines as separators.
:::

## 13.4 Non-advancing I/O and inquire

`advance='no'` leaves the file position within the current record, so you can write a line in pieces or read a line of unknown length in chunks. `size=` returns how many characters were read:

```fortran
program non_advancing
    implicit none
    integer :: i, u, ios, n_read
    character(len=8) :: chunk
    logical :: exists
    integer :: file_size

    do i = 1, 5                                        ! a progress bar on one line
        write (*, '(a)', advance='no') '#'
    end do
    print '(a)', ' done'

    open (newunit=u, file='long_line.txt', status='replace', action='readwrite')
    write (u, '(a)') repeat('abcdefghij', 3)           ! a 30-character line
    rewind (u)
    do                                                 ! read it 8 characters at a time
        read (u, '(a)', advance='no', size=n_read, iostat=ios) chunk
        write (*, '(3a)', advance='no') '[', chunk(1:n_read), ']'
        if (is_iostat_eor(ios) .or. is_iostat_end(ios)) exit     ! end of record: the line is complete
    end do
    print *
    close (u)

    inquire (file='long_line.txt', exist=exists, size=file_size)
    print '(a, l1, a, i0, a)', 'exists: ', exists, ', size: ', file_size, ' bytes'
    open (newunit=u, file='long_line.txt')
    close (u, status='delete')
end program non_advancing
```

`inquire` asks about a file (`exist`, `size`, `opened`, `number`) or a unit (`opened`, `name`, `access`, …) without opening it. Check `exist` before `status='old'` if a missing file should be handled rather than fatal.

## 13.5 Binary I/O: unformatted and stream access

Text is portable and readable but large and slow: writing a double as `es24.16` takes 24 bytes and a decimal conversion; in binary it's 8 bytes and a memory copy, with **no loss of precision**. Fortran has two binary modes:

- **Unformatted sequential** (`form='unformatted'`): each `write` produces one **record**, framed by 4-byte record-length markers before and after. Reads must mirror the writes record by record. The markers are compiler conventions (gfortran and Intel agree), not part of the standard.
- **Stream** (`access='stream'`, Fortran 2003): a plain byte stream with no markers, positioned with `pos=`. This is what C, Python (`numpy.fromfile`) and most file formats expect.

```fortran
program binary_io
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32
    implicit none
    real(dp) :: field(4, 3), back(4, 3)
    integer(int32) :: nx, ny
    integer :: u, i, file_size

    field = reshape([(0.1_dp * i, i = 1, 12)], [4, 3])

    open (newunit=u, file='field.bin', access='stream', form='unformatted', status='replace')
    write (u) int(size(field, 1), int32), int(size(field, 2), int32)   ! a header: the dimensions
    write (u) field                                                   ! then the data, column-major
    close (u)

    inquire (file='field.bin', size=file_size)
    print '(a, i0, a)', 'file size: ', file_size, ' bytes (2 x 4 + 12 x 8 = 104)'

    open (newunit=u, file='field.bin', access='stream', form='unformatted', status='old')
    read (u) nx, ny
    read (u) back(1:nx, 1:ny)
    read (u, pos=9 + 8 * 5) back(2, 2)                                ! random access: element 6 (pos counts bytes from 1)
    close (u, status='delete')
    print '(a, 2i3)', 'dimensions read back: ', nx, ny
    print '(a, l1)', 'identical after the round trip: ', all(abs(back - field) <= 0.0_dp)
end program binary_io
```

:::quiz single
A C program must read an array of 1000 doubles that your Fortran code writes. Which `open` is the right choice?
- [ ] `form='formatted'`, writing with `es24.16`, because binary is never portable
- [ ] `form='unformatted'` with the default sequential access
- [x] `access='stream', form='unformatted'`, writing the array with one `write`
- [ ] `access='direct', recl=8000`
> Stream access writes the raw bytes with no record markers, exactly what `fread` expects. Sequential unformatted files add compiler-specific 4-byte markers around each record; text would work but is three times larger and slower.
:::

Portability notes for binary files:

- **Byte order**: virtually all current machines are little-endian. gfortran's `convert='big_endian'` on `open` (an extension) reads files from old big-endian machines.
- **Write explicit kinds** (`int32`, `real64`), never default `integer`, whose size depends on compiler flags.
- **Write a header** with a format identifier, a version number and the array dimensions, so files are self-describing and readers can check what they got. For anything shared between programs, prefer an established format with libraries: **HDF5** or **NetCDF** (Module 29).

## 13.6 Tables and CSV

To read a table of unknown length, either count the lines first and allocate, or grow an array while reading (Module 6). Writing CSV is a matter of formats:

```fortran
program csv_roundtrip
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer :: u, ios, n, i
    real(dp), allocatable :: t(:), y(:)
    character(len=256) :: header

    open (newunit=u, file='decay.csv', status='replace', action='write')
    write (u, '(a)') 'time,activity'
    do i = 0, 6
        write (u, '(f0.2, ",", es14.7)') 0.5_dp * i, 1000.0_dp * exp(-0.5_dp * i / 1.5_dp)
    end do
    close (u)

    open (newunit=u, file='decay.csv', status='old', action='read')
    read (u, '(a)') header                         ! skip the header line
    n = 0
    do                                             ! pass 1: count the data lines
        read (u, *, iostat=ios)
        if (ios /= 0) exit
        n = n + 1
    end do
    allocate (t(n), y(n))
    rewind (u)
    read (u, '(a)') header
    do i = 1, n                                    ! pass 2: list-directed input accepts the commas
        read (u, *) t(i), y(i)
    end do
    close (u, status='delete')
    print '(a, a, a, i0)', 'columns: ', trim(header), ', rows: ', n
    print '(a, f8.4)', 'half-life from the data: ', &
          (t(n) - t(1)) * log(2.0_dp) / log(y(1) / y(n))
end program csv_roundtrip
```

An empty `read (u, *, iostat=ios)` skips a line. List-directed input treats commas as separators, so simple numeric CSV reads directly; CSV with quoted text fields or missing values needs a line-by-line parser (Module 7). The decay constant fitted from the first and last points gives back the half-life used to generate the data: 1.5 × ln 2 ≈ 1.04.

:::exercise Read a whitespace table with comments
Write a subroutine `read_table(u, x, y, n_bad)` in a module `tables` that reads from an already-open formatted unit `u` lines containing two reals each, skipping blank lines and lines starting with `#`, and returning the values in allocatable arrays `x` and `y` (sized exactly to the number of good lines). Lines that don't contain two numbers are counted in `n_bad` and skipped. Read each line into a character buffer first, then parse the buffer with an internal read.

```fortran starter
module tables
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine read_table(u, x, y, n_bad)
        integer, intent(in) :: u
        real(dp), allocatable, intent(out) :: x(:), y(:)
        integer, intent(out) :: n_bad
        allocate (x(0), y(0))
        n_bad = u
    end subroutine read_table
end module tables
```

```fortran solution
module tables
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine read_table(u, x, y, n_bad)
        integer, intent(in) :: u
        real(dp), allocatable, intent(out) :: x(:), y(:)
        integer, intent(out) :: n_bad
        character(len=512) :: line
        real(dp) :: a, b
        integer :: ios, n
        allocate (x(16), y(16))
        n = 0
        n_bad = 0
        do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '#') cycle
            read (line, *, iostat=ios) a, b
            if (ios /= 0) then
                n_bad = n_bad + 1
                cycle
            end if
            if (n == size(x)) then                     ! grow by doubling
                x = [x, x]
                y = [y, y]
            end if
            n = n + 1
            x(n) = a
            y(n) = b
        end do
        x = x(1:n)                                     ! shrink to the exact size
        y = y(1:n)
    end subroutine read_table
end module tables
```

```fortran tests
program test_tables
    use tables
    use check_mod
    implicit none
    real(dp), allocatable :: x(:), y(:)
    integer :: u, n_bad, i
    open (newunit=u, status='scratch', action='readwrite')
    write (u, '(a)') '# x   y'
    write (u, '(a)') '1.0  2.0'
    write (u, '(a)') ''
    write (u, '(a)') '   # indented comment'
    write (u, '(a)') '3.5e0, -1'
    write (u, '(a)') 'oops'
    do i = 1, 30
        write (u, '(f6.1, 1x, f6.1)') real(i, dp), real(2 * i, dp)
    end do
    rewind (u)
    call read_table(u, x, y, n_bad)
    close (u)
    call check_eq('rows read', size(x), 32)
    call check_eq('bad lines', n_bad, 1)
    call check_close('first row', [x(1), y(1)], [1.0_dp, 2.0_dp], 0.0_dp)
    call check_close('comma-separated row', [x(2), y(2)], [3.5_dp, -1.0_dp], 0.0_dp)
    call check_close('last row', [x(32), y(32)], [30.0_dp, 60.0_dp], 0.0_dp)
    call check_done()
end program test_tables
```

**Line by line.** Reading the whole line into a buffer first means a bad line can be skipped without the file position getting confused: the internal `read (line, *, iostat=ios)` either converts two numbers or fails harmlessly. `adjustl` lets comment lines be indented. The arrays grow by doubling with the array constructor `[x, x]` (simple; `move_alloc` avoids one copy) and are trimmed at the end with `x = x(1:n)`, which reallocates on assignment. The test writes its data to a **scratch** file, which the system deletes when it's closed.
:::

:::exercise Validated namelist input
Write a subroutine `read_grid(u, g, ok, msg)` in a module `grid_input` that reads the namelist

```text
&grid  nx = 64, ny = 32, lx = 2.0, ly = 1.0 /
```

from the open unit `u` into a `grid_t` (components `nx`, `ny`, `lx`, `ly`, `dx`, `dy`). Variables missing from the input keep the defaults nx = ny = 16, lx = ly = 1.0. After reading, set `dx = lx/nx`, `dy = ly/ny`. Set `ok = .false.` and a message in `msg` (a deferred-length string) if the namelist can't be read (use `iostat` and `iomsg`), or if any size or length is not positive.

```fortran starter
module grid_input
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    type :: grid_t
        integer :: nx = 0, ny = 0
        real(dp) :: lx = 0.0_dp, ly = 0.0_dp, dx = 0.0_dp, dy = 0.0_dp
    end type grid_t
contains
    subroutine read_grid(u, g, ok, msg)
        integer, intent(in) :: u
        type(grid_t), intent(out) :: g
        logical, intent(out) :: ok
        character(len=:), allocatable, intent(out) :: msg
        g%nx = u
        ok = .true.
        msg = ''
    end subroutine read_grid
end module grid_input
```

```fortran solution
module grid_input
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    type :: grid_t
        integer :: nx = 0, ny = 0
        real(dp) :: lx = 0.0_dp, ly = 0.0_dp, dx = 0.0_dp, dy = 0.0_dp
    end type grid_t
contains
    subroutine read_grid(u, g, ok, msg)
        integer, intent(in) :: u
        type(grid_t), intent(out) :: g
        logical, intent(out) :: ok
        character(len=:), allocatable, intent(out) :: msg
        integer :: nx, ny, ios
        real(dp) :: lx, ly
        character(len=256) :: iomsg
        namelist /grid/ nx, ny, lx, ly

        nx = 16                                   ! defaults, kept for variables not in the input
        ny = 16
        lx = 1.0_dp
        ly = 1.0_dp
        ok = .false.
        read (u, nml=grid, iostat=ios, iomsg=iomsg)
        if (ios /= 0) then
            msg = 'cannot read &grid: ' // trim(iomsg)
            return
        end if
        if (nx <= 0 .or. ny <= 0) then
            msg = 'nx and ny must be positive'
            return
        end if
        if (.not. (lx > 0.0_dp .and. ly > 0.0_dp)) then
            msg = 'lx and ly must be positive'
            return
        end if
        g = grid_t(nx, ny, lx, ly, lx / nx, ly / ny)
        ok = .true.
        msg = 'ok'
    end subroutine read_grid
end module grid_input
```

```fortran tests
program test_grid_input
    use grid_input
    use check_mod
    implicit none
    type(grid_t) :: g
    logical :: ok
    character(len=:), allocatable :: msg
    integer :: u
    open (newunit=u, status='scratch', action='readwrite')
    write (u, '(a)') '&grid nx = 64, lx = 2.0 /'
    write (u, '(a)') '&grid nx = 8, ny = -4 /'
    write (u, '(a)') '&grid nz = 3 /'
    rewind (u)
    call read_grid(u, g, ok, msg)
    call check('first namelist is valid', ok)
    call check_eq('nx from input', g%nx, 64)
    call check_eq('ny default', g%ny, 16)
    call check_close('dx = lx / nx', g%dx, 2.0_dp / 64, 1.0e-15_dp)
    call check_close('dy from defaults', g%dy, 1.0_dp / 16, 1.0e-15_dp)
    call read_grid(u, g, ok, msg)
    call check('negative ny rejected', .not. ok)
    call check_eq('message for bad sizes', msg, 'nx and ny must be positive')
    call read_grid(u, g, ok, msg)
    call check('unknown variable rejected', .not. ok)
    call check('message mentions &grid', index(msg, '&grid') > 0)
    call check_done()
end program test_grid_input
```

**Line by line.** A namelist group can only contain variables, not components, so the input is read into local variables preset to the defaults; anything absent from the input keeps its default. Each `read (u, nml=grid)` reads the next `&grid … /` group in the file, which is how the test feeds three cases from one scratch file. An unknown name such as `nz` makes the read fail with `ios > 0`, and `iomsg` holds the compiler's explanation. The test `.not. (lx > 0 .and. ly > 0)` also rejects NaN, which every comparison treats as false. Only when everything is valid is the result built with the structure constructor, so a failed call never returns a half-filled grid.
:::

## Challenge questions

**1.** A program writes `write (u) n` and then `write (u) a(1:n)` to an unformatted sequential file, and another program reads it with `read (u) n, a(1:n)`. Why does this fail?

:::answer Answer
Unformatted sequential files are organised in records: each `write` statement produces one record, framed by length markers. Here the data are in two records, but the single `read` statement tries to get n and the array from the first record, which only holds n, so it fails with an error like "I/O past end of record". The reads must mirror the writes: `read (u) n` then `read (u) a(1:n)`. Stream access has no records, so with `access='stream'` the combined read would work.
:::

**2.** Why should results meant for later analysis be written in binary or with a format like `es24.16`, rather than with `print *`?

:::answer Answer
`print *` chooses a compiler-dependent layout and often fewer digits than needed to reproduce a double exactly (a real64 needs 17 significant digits to round-trip). Data written that way may be truncated, and the layout may change between compilers, breaking scripts that parse it. An explicit format with enough digits (`es24.16`, or `g0` for exact round-tripping in recent compilers) is reproducible and parseable; binary is exact, smaller and faster, at the cost of human readability and with the portability caveats of section 13.5.
:::

**3.** What does a field of asterisks such as `******` in output mean, and how do you prevent it?

:::answer Answer
The value didn't fit in the field width of its edit descriptor (for example 12345.6 with `f6.2`, or a negative number filling every column), so Fortran printed asterisks instead of a wrong-looking number. Use a wider field, an exponent format (`es12.4`) for values of unpredictable magnitude, or the minimal-width descriptors `i0`, `f0.d` and `g0`, which always fit the value.
:::

## Module project: a checkpoint/restart system

**Goal.** Long simulations must survive crashes and queue time limits by saving their state periodically and restarting from the last checkpoint. Write a module `checkpoint` that:

- saves a simulation state (step number, time, the arrays of positions and velocities, a random-number seed) to a **binary stream file** with a header: a magic string, a format version, and the array dimensions;
- writes to a temporary file and renames it only when complete, so a crash during writing never destroys the previous checkpoint;
- reads a checkpoint back, validating the magic string, version and sizes, and returning a clear error message instead of stopping;
- exports a CSV summary of the state.

The driver simulates a few steps, checkpoints, perturbs the state, restores it, and verifies that the restored state is **bit-for-bit identical**.

:::answer Full solution with line-by-line explanation
```fortran
module checkpoint
    use, intrinsic :: iso_fortran_env, only: dp => real64, int32, int64
    implicit none
    private
    public :: dp, state_t, save_checkpoint, load_checkpoint, write_csv

    character(len=8), parameter :: magic = 'FMCHKPT1'
    integer(int32), parameter :: version = 2

    type :: state_t
        integer(int64) :: step = 0
        real(dp) :: time = 0.0_dp
        real(dp), allocatable :: r(:, :), v(:, :)       ! r(3, n), v(3, n)
        integer(int32) :: seed = 0
    end type state_t

contains

    subroutine save_checkpoint(s, filename, ok, msg)
        type(state_t), intent(in) :: s
        character(len=*), intent(in) :: filename
        logical, intent(out) :: ok
        character(len=:), allocatable, intent(out) :: msg
        integer :: u, ios
        character(len=256) :: iomsg
        character(len=:), allocatable :: tmp

        ok = .false.
        tmp = filename // '.tmp'
        open (newunit=u, file=tmp, access='stream', form='unformatted', status='replace', &
              action='write', iostat=ios, iomsg=iomsg)
        if (ios /= 0) then
            msg = 'cannot create ' // tmp // ': ' // trim(iomsg)
            return
        end if
        write (u, iostat=ios, iomsg=iomsg) magic, version, int(size(s%r, 2), int64), &
                                           s%step, s%time, s%seed, s%r, s%v
        if (ios /= 0) then
            msg = 'write failed: ' // trim(iomsg)
            close (u, status='delete')
            return
        end if
        close (u)
        call rename_file(tmp, filename, ok)            ! only now replace the old checkpoint
        msg = 'saved'
        if (.not. ok) msg = 'could not rename ' // tmp
    end subroutine save_checkpoint

    !> Replace dest by src. Standard Fortran has no rename, so copy the bytes and delete src.
    subroutine rename_file(src, dest, ok)
        character(len=*), intent(in) :: src, dest
        logical, intent(out) :: ok
        integer :: uin, uout, nbytes, ios
        character(len=1), allocatable :: bytes(:)
        ok = .false.
        inquire (file=src, size=nbytes)
        if (nbytes < 0) return
        allocate (bytes(nbytes))
        open (newunit=uin, file=src, access='stream', form='unformatted', status='old', action='read')
        read (uin, iostat=ios) bytes
        close (uin, status='delete')
        if (ios /= 0) return
        open (newunit=uout, file=dest, access='stream', form='unformatted', status='replace', &
              action='write', iostat=ios)
        if (ios /= 0) return
        write (uout, iostat=ios) bytes
        close (uout)
        ok = ios == 0
    end subroutine rename_file

    subroutine load_checkpoint(s, filename, ok, msg)
        type(state_t), intent(inout) :: s
        character(len=*), intent(in) :: filename
        logical, intent(out) :: ok
        character(len=:), allocatable, intent(out) :: msg
        character(len=8) :: file_magic
        integer(int32) :: file_version
        integer(int64) :: n
        integer :: u, ios, nbytes
        character(len=256) :: iomsg
        logical :: exists

        ok = .false.
        inquire (file=filename, exist=exists, size=nbytes)
        if (.not. exists) then
            msg = 'no checkpoint file ' // filename
            return
        end if
        open (newunit=u, file=filename, access='stream', form='unformatted', status='old', &
              action='read', iostat=ios, iomsg=iomsg)
        if (ios /= 0) then
            msg = trim(iomsg)
            return
        end if
        read (u, iostat=ios) file_magic, file_version, n
        if (ios /= 0 .or. file_magic /= magic) then
            msg = filename // ' is not a checkpoint file'
        else if (file_version /= version) then
            write (iomsg, '(a, i0, a, i0)') 'unsupported version ', file_version, ', expected ', version
            msg = trim(iomsg)
        else if (nbytes /= 8 + 4 + 8 + 8 + 8 + 4 + 2 * 3 * 8 * n) then
            msg = 'checkpoint file is truncated or corrupt (wrong size)'
        else
            if (allocated(s%r)) deallocate (s%r)
            if (allocated(s%v)) deallocate (s%v)
            allocate (s%r(3, n), s%v(3, n))
            read (u, iostat=ios, iomsg=iomsg) s%step, s%time, s%seed, s%r, s%v
            if (ios /= 0) then
                msg = 'read failed: ' // trim(iomsg)
            else
                ok = .true.
                msg = 'loaded'
            end if
        end if
        close (u)
    end subroutine load_checkpoint

    subroutine write_csv(s, filename)
        type(state_t), intent(in) :: s
        character(len=*), intent(in) :: filename
        integer :: u, i
        open (newunit=u, file=filename, status='replace', action='write')
        write (u, '(a)') 'particle,x,y,z,vx,vy,vz'
        do i = 1, size(s%r, 2)
            write (u, '(i0, 6(",", es24.16))') i, s%r(:, i), s%v(:, i)
        end do
        close (u)
    end subroutine write_csv

end module checkpoint

program checkpoint_demo
    use, intrinsic :: iso_fortran_env, only: int64
    use checkpoint
    implicit none
    type(state_t) :: s, saved
    logical :: ok
    character(len=:), allocatable :: msg
    integer, parameter :: n = 100
    integer :: step, u, lines, ios
    real(dp), parameter :: dt = 0.01_dp

    allocate (s%r(3, n), s%v(3, n))
    call random_seed()
    call random_number(s%r)
    call random_number(s%v)
    s%v = s%v - 0.5_dp
    s%seed = 12345
    do step = 1, 50                                    ! a trivial "simulation": free flight in a box
        s%r = modulo(s%r + dt * s%v, 1.0_dp)
        s%step = s%step + 1
        s%time = s%time + dt
    end do

    call save_checkpoint(s, 'state.chk', ok, msg)
    print '(2a)', 'save:  ', msg
    saved = s                                          ! a reference copy (deep copy of the arrays)

    s%r = -1.0_dp                                      ! simulate losing the state
    s%step = 0
    call load_checkpoint(s, 'state.chk', ok, msg)
    print '(2a)', 'load:  ', msg
    print '(a, i0, a, f4.2)', 'step ', s%step, ', time ', s%time
    print '(a, l1)', 'bit-for-bit identical: ', &
          all(transfer(s%r, [0_int64]) == transfer(saved%r, [0_int64])) .and. &
          all(transfer(s%v, [0_int64]) == transfer(saved%v, [0_int64]))

    open (newunit=u, file='state.chk', access='stream', form='unformatted', status='old')
    write (u, pos=1) 'GARBAGE!'                        ! corrupt the magic string
    close (u)
    call load_checkpoint(s, 'state.chk', ok, msg)
    print '(2a)', 'load after corruption: ', msg
    call load_checkpoint(s, 'missing.chk', ok, msg)
    print '(2a)', 'load of a missing file: ', msg

    call write_csv(saved, 'state.csv')
    open (newunit=u, file='state.csv', status='old')
    lines = 0
    do
        read (u, *, iostat=ios)
        if (ios /= 0) exit
        lines = lines + 1
    end do
    close (u, status='delete')
    print '(a, i0, a)', 'CSV written with ', lines, ' lines'
    open (newunit=u, file='state.chk')
    close (u, status='delete')
end program checkpoint_demo
```

**The file layout.** A stream file holding, in order: an 8-character magic string, a 4-byte version, an 8-byte particle count, the step, time and seed, then the position and velocity arrays. A single `write` statement writes them all back to back; explicit kinds (`int32`, `int64`, `real64`) fix every field's size, so the expected file size can be computed and checked on loading.

**Safe saving.** Writing directly over the old checkpoint is dangerous: if the job is killed halfway, you lose both the old and the new state. The data go to `state.chk.tmp` first, and only a complete file replaces `state.chk`. Standard Fortran has no `rename`, so `rename_file` copies the bytes; real codes call the C library's `rename` through C interoperability (Module 20), which is atomic on POSIX file systems.

**Validation on loading.** The loader checks, in order: that the file exists (`inquire`), that it starts with the magic string, that its version is supported, and that its size matches the dimensions in its header (catching truncated files). Every failure returns a message instead of stopping, so the caller can decide to start from scratch or try an older checkpoint.

**Bit-for-bit checking.** Comparing reals with `==` triggers `-Wcompare-reals`, and doesn't distinguish −0.0 from 0.0 anyway. `transfer(x, [0_int64])` reinterprets the bits of the real array as an array of 64-bit integers (the array mold makes the result an array), which can be compared exactly. A restart that's bit-for-bit identical means a restarted run continues exactly as an uninterrupted one would.

**Extensions.** Keep the last three checkpoints with rotating names; add a CRC32 checksum of the data to the header and verify it on loading; write the same state to HDF5 and compare file sizes and read speeds; make the format endian-aware by storing a known integer such as 1 in the header and checking how it reads back.
:::
