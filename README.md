# Fortran Mastery: modern Fortran for science and engineering

An interactive course in modern Fortran, from a first program to parallel computing on clusters and GPUs. Every example compiles and runs in the browser with gfortran 15, every concept has a quiz and an auto-graded coding exercise, and every module ends with a substantial project with a line-by-line solution.

**Website:** https://gokaran-shukla.github.io/fortran-course/

## What makes it different

- **29 modules, about 255 hours**, from `implicit none` to MPI, OpenMP, coarrays and GPUs, weighted towards what matters in scientific computing: whole-array programming and memory layout, numerical accuracy, numerical methods, performance and parallelism.
- **Compile and run every example in the browser** (gfortran 15 through Compiler Explorer) with `-std=f2018 -Wall -Wextra -fcheck=all`: break the code on purpose and read the compiler's diagnostics and the run-time checks. A **🛡 FP traps** switch adds `-ffpe-trap` to stop at the first NaN or overflow. OpenMP, coarray and legacy fixed-form examples are compiled with the right flags automatically.
- **58 auto-graded exercises**: write the code in the page, press ▶ Run tests, see which checks pass; then read the line-by-line solution. Progress is saved in the browser.
- **58 quizzes** (single and multiple answer) with explanations, a **Practice Arena** with spaced repetition, and **challenge questions** with full answers in every module.
- **7 step-by-step memory diagrams** and **interactive widgets**: column-major storage, array sections, IEEE floating-point bits, integer bits, sorting, caches.
- **29 projects** with complete, explained solutions: physics and numerics you can reuse, from a Boris particle pusher and a multigrid Poisson solver to liquid-argon molecular dynamics and the kagome band structure.
- **Everything is tested.** A checker compiles and runs every runnable example (expected warnings, errors and exit codes included) and every exercise solution against its tests, and verifies that no starter code already passes. The MPI and multi-image coarray programs were verified with Open MPI and OpenCoarrays on several process counts.

## Syllabus

**Part I · Foundations**

| # | Module | Project | Time |
|---|---|---|---|
| 01 | [How Fortran Works](https://gokaran-shukla.github.io/fortran-course/modules/01-how-fortran-works.html) | a projectile-motion table printer that compares a numerical trajectory with the exact one | 7 h |
| 02 | [Types, Kinds and Numbers](https://gokaran-shukla.github.io/fortran-course/modules/02-types-kinds-and-numbers.html) | a numerical-precision explorer that measures machine epsilon, overflow and cancellation errors for every available kind | 8 h |
| 03 | [Control Flow](https://gokaran-shukla.github.io/fortran-course/modules/03-control-flow.html) | a logistic-map explorer that classifies long-term behaviour (fixed points, cycles, chaos) across a range of growth rates | 7 h |
| 04 | [Procedures: Functions and Subroutines](https://gokaran-shukla.github.io/fortran-course/modules/04-procedures.html) | a numerical calculus toolkit with central differences, Richardson extrapolation and recursive adaptive Simpson integration | 8 h |
| 05 | [Arrays I: Whole-Array Programming](https://gokaran-shukla.github.io/fortran-course/modules/05-arrays-whole-array-programming.html) | Conway's Game of Life on a torus, written entirely with whole-array operations | 10 h |

**Part II · Modern Fortran**

| # | Module | Project | Time |
|---|---|---|---|
| 06 | [Arrays II: Allocatable Arrays, Array Arguments and Performance](https://gokaran-shukla.github.io/fortran-course/modules/06-arrays-dynamic-and-performance.html) | a measurement analyser that reads an unknown amount of data, grows its storage, filters outliers, smooths and histograms the data | 10 h |
| 07 | [Characters and Strings](https://gokaran-shukla.github.io/fortran-course/modules/07-characters-and-strings.html) | a parser for "key = value" input files with sections, comments, typed lookups and clear error messages | 7 h |
| 08 | [Modules and Program Organisation](https://gokaran-shukla.github.io/fortran-course/modules/08-modules-and-program-organisation.html) | a physical-constants and units library in several modules, used to compute atomic-physics quantities | 8 h |
| 09 | [Derived Types and Operator Overloading](https://gokaran-shukla.github.io/fortran-course/modules/09-derived-types-and-operator-overloading.html) | a 3-D vector and particle library with overloaded operators, used to simulate a charged particle in electric and magnetic fields with the Boris pusher | 8 h |
| 10 | [Object-Oriented Fortran](https://gokaran-shukla.github.io/fortran-course/modules/10-object-oriented-fortran.html) | a pluggable ODE-integrator framework where Euler, RK4 and velocity Verlet are interchangeable objects driving any physical system | 8 h |
| 11 | [Pointers and Dynamic Data Structures](https://gokaran-shukla.github.io/fortran-course/modules/11-pointers-and-dynamic-data-structures.html) | a binary search tree of words with insertion, lookup, in-order traversal, height and cleanup, used to count word frequencies in a text read from standard input | 7 h |
| 12 | [Generic Programming](https://gokaran-shukla.github.io/fortran-course/modules/12-generic-programming.html) | a string-keyed hash table storing integers, reals and strings, with a generic set/get interface, open addressing and automatic resizing | 6 h |

**Part III · I/O and Numerical Methods**

| # | Module | Project | Time |
|---|---|---|---|
| 13 | [Input and Output](https://gokaran-shukla.github.io/fortran-course/modules/13-input-and-output.html) | a simulation checkpoint system that writes and reads back a binary restart file with a header, verifies it, and exports a CSV summary | 8 h |
| 14 | [Floating Point and Numerical Accuracy](https://gokaran-shukla.github.io/fortran-course/modules/14-floating-point-and-numerical-accuracy.html) | an accuracy laboratory that measures the error of naive and stable algorithms against quadruple-precision references | 9 h |
| 15 | [Numerical Linear Algebra](https://gokaran-shukla.github.io/fortran-course/modules/15-numerical-linear-algebra.html) | the normal modes of a chain of masses and springs, from the dynamical matrix to frequencies and mode shapes, checked against the analytic dispersion relation | 10 h |
| 16 | [Differential Equations and Integration](https://gokaran-shukla.github.io/fortran-course/modules/16-differential-equations-and-integration.html) | a Kepler orbit with eccentricity 0.9 integrated for 100 periods with fixed-step RK4, adaptive Dormand–Prince and Störmer–Verlet, comparing energy, angular momentum, orbit precession and cost | 10 h |
| 17 | [Roots, Optimisation, Interpolation and FFT](https://gokaran-shukla.github.io/fortran-course/modules/17-roots-optimisation-interpolation-fft.html) | a spectrum analyser that finds the frequencies, amplitudes and damping of a noisy signal with the FFT, peak interpolation and a least-squares fit | 9 h |
| 18 | [Random Numbers and Monte Carlo](https://gokaran-shukla.github.io/fortran-course/modules/18-random-numbers-and-monte-carlo.html) | the 2-D Ising model by Metropolis Monte Carlo, measuring energy, magnetisation, specific heat and susceptibility across the phase transition and comparing with Onsager's exact critical temperature | 8 h |

**Part IV · Software Engineering**

| # | Module | Project | Time |
|---|---|---|---|
| 19 | [Testing, Debugging and Build Tools](https://gokaran-shukla.github.io/fortran-course/modules/19-testing-debugging-and-build-tools.html) | a small unit-testing framework in pure Fortran, with test registration, fixtures, approximate comparisons and a summary report, used to test a statistics module | 8 h |
| 20 | [Interoperability with C and Python](https://gokaran-shukla.github.io/fortran-course/modules/20-interoperability-with-c-and-python.html) | a C-interop utility module (atomic file rename, strtod-based parsing, generic qsort, elapsed-time clock) and a bind(c) numerical library ready to be called from C and Python | 8 h |
| 21 | [Legacy Fortran and Modernisation](https://gokaran-shukla.github.io/fortran-course/modules/21-legacy-fortran-and-modernisation.html) | modernising a FORTRAN 77 heat-equation solver step by step, with a regression test proving the results are bit-for-bit identical | 8 h |

**Part V · Performance and Parallel Computing**

| # | Module | Project | Time |
|---|---|---|---|
| 22 | [Performance Engineering](https://gokaran-shukla.github.io/fortran-course/modules/22-performance-engineering.html) | speeding up a Lennard-Jones force calculation from an all-pairs O(N²) loop to an O(N) cell-list algorithm, with timings and a correctness check at every step | 10 h |
| 23 | [Shared-Memory Parallelism with OpenMP](https://gokaran-shukla.github.io/fortran-course/modules/23-openmp.html) | the Mandelbrot set computed in parallel, comparing schedules for an unbalanced workload, measuring speed-up and estimating the set's area | 10 h |
| 24 | [Parallel Fortran with Coarrays](https://gokaran-shukla.github.io/fortran-course/modules/24-coarrays.html) | a 1-D heat-equation solver decomposed across images with halo exchange through coarrays, verified against the serial solution | 8 h |
| 25 | [MPI and GPUs](https://gokaran-shukla.github.io/fortran-course/modules/25-mpi-and-gpus.html) | the heat-equation solver of Module 24 with MPI halo exchange (verified on 1–4 ranks) and with GPU directives | 12 h |

**Part VI · Capstones and Practice**

| # | Module | Project | Time |
|---|---|---|---|
| 26 | [Capstone: Molecular Dynamics](https://gokaran-shukla.github.io/fortran-course/modules/26-capstone-molecular-dynamics.html) | simulate liquid argon at its triple point, check energy conservation, and compare the computed structure and dynamics with experiment | 12 h |
| 27 | [Capstone: PDE Solvers](https://gokaran-shukla.github.io/fortran-course/modules/27-capstone-pde-solvers.html) | a 2-D Poisson solver comparing Jacobi, red–black SOR and a multigrid V-cycle, verified to second-order accuracy with a manufactured solution | 12 h |
| 28 | [Capstone: Quantum Mechanics and Band Structures](https://gokaran-shukla.github.io/fortran-course/modules/28-capstone-quantum-mechanics.html) | the band structure and density of states of the kagome lattice, with its flat band and Dirac points, computed by diagonalising the Bloch Hamiltonian at thousands of k-points | 12 h |
| 29 | [Fortran in Practice](https://gokaran-shukla.github.io/fortran-course/modules/29-fortran-in-practice.html) | a small production-style simulation program with command-line options, a namelist input, logging, provenance, timing, checkpoints and CSV output | 6 h |

## Repository layout

```text
content/          one markdown file per module, plus _plan.md and _cheatsheet.md
assets/           app.js (runner, quizzes, exercises, progress), widgets.js, styles, harness.f90
tools/build.py    renders content/ into the static site in docs/
tools/check.py    compiles and runs every example and exercise with gfortran
docs/             the generated website (served by GitHub Pages)
```

### Authoring syntax

````text
```fortran              compiled and run: must be warning-free and exit with status 0
```fortran error        must fail to compile or fail at run time
```fortran warn         must produce a compiler warning (and still run cleanly)
```fortran exit         must exit with a non-zero status (error stop, a trapped exception)
```fortran norun        displayed only (MPI, GPU, library calls, fragments)
```stdin                directly after a fortran block: its standard input

flag words after the kind, in any combination:
  omp      -fopenmp                    caf      -fcoarray=single
  legacy   -std=legacy -ffixed-form    fast     -O2 -fcheck=no-all (for timings)
  trap     -ffpe-trap=invalid,zero,overflow
  temps    -Warray-temporaries

:::quiz single | multi            :::answer Optional title         :::note / warn / deep / tip
Question                          markdown (hidden until clicked)  callout box
- [ ] wrong                       :::                              :::
- [x] right
> explanation
:::

:::exercise Title
prompt
```fortran starter   ```fortran solution   ```fortran tests      (flag words may follow, e.g. omp)
module m ...         module m ...          program t
```                  ```                       use m
                                               use check_mod      ! check, check_eq, check_close, check_done
                                               call check_eq('label', got, expected)
                                               call check_done()
                                           end program t
                                           ```
**Line by line.** explanation
:::

:::mem Title          step-through memory diagram (optional ```fortran block, then steps)
@ LINE | caption
stack main
  x : real(dp) = 1.5 *
  p : real_ptr -> main.x
heap
  #a1 : real(dp)(3) = 1 | 2 | 3
:::

:::flow a -> [stage] -> b
:::widget colmajor m=4 n=5 | slicer | floatbits value=0.1 | intbits bits=8 value=127 | sortviz | cachesim
````

### Build locally

```bash
python3 -m pip install markdown pygments
python3 tools/check.py           # compile and run every example (needs gfortran)
python3 tools/check.py "13-*"    # just one module; SHOW=1 prints program output, SLOW=2 flags slow runs
python3 tools/build.py           # generate docs/
python3 -m http.server -d docs 8000    # open http://localhost:8000
```

## Author

**Gokaran Shukla** · https://gokaran-shukla.github.io

## License

Course text: CC BY 4.0. Code: MIT. See `LICENSE`.
