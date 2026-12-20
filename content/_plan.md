## Study plan and how the course is weighted

The course runs to about **255 hours** and is deliberately **unequal**. Fortran exists to turn mathematics into fast programs, so the heaviest weight goes to what makes a Fortran programmer effective in science and engineering: **whole-array programming and memory layout, modules and derived types, numerical accuracy and numerical methods, and performance and parallel computing**. Parts II, III and V together make up nearly 60% of the course, and the capstones put all of it to work.

| Part | Modules | Level | Hours | Share |
|---|---|---|---|---|
| I · Foundations | 01–05 | Beginner | 40 h | 16% |
| II · Modern Fortran ★ | 06–12 | Intermediate | 54 h | 21% |
| III · I/O and Numerical Methods ★ | 13–18 | Intermediate–Advanced | 54 h | 21% |
| IV · Software Engineering | 19–21 | Advanced | 24 h | 9% |
| V · Performance and Parallel Computing ★ | 22–25 | Expert | 40 h | 16% |
| VI · Capstones and Practice | 26–29 | Expert | 42 h | 17% |

**Choose a pace**

| Pace | Daily time | Finishes in | Suggested rhythm |
|---|---|---|---|
| Steady | 1 h/day | about 8–9 months | one section a day, the module project at the weekend |
| Focused | 2 h/day | about 18 weeks | one module per 4–5 days |
| Intensive | 5 h/day | about 7 weeks | one module per 2 days, project included |

**The method that works**

1. **Predict, then run.** Before pressing ▶ Run, write down what you expect the program to print. Wrong predictions are where learning happens.
2. **Break things on purpose.** Go one past the end of an array, divide by zero, mix kinds, call a procedure with the wrong arguments, and read the compiler's message or the run-time error. Every example is compiled with `-fcheck=all`, so mistakes are caught and reported with a line number.
3. **Step through every 🧠 memory diagram and every array widget** until column-major order, array sections, allocatable arrays and pointers are second nature.
4. **Solve every auto-graded exercise** (one per concept): press ▶ Run tests until all pass, then read the line-by-line walkthrough even if you passed.
5. **Quizzes are not optional.** Retry until you are correct *and* can explain why each wrong option is wrong.
6. **Build each module project yourself first.** Open the solution only to compare, then type it in and run it.
7. **Install a compiler too.** gfortran (part of GCC) is free on every platform; also try Intel `ifx` and LLVM `flang`, and build multi-file projects with the Fortran Package Manager (`fpm`) from Module 19 on.
8. **Spaced repetition:** once a week, do 20 questions in the [Practice Arena](arena.html), drawn from your review deck.

**Prerequisites:** none for Part I; school algebra helps. Part III assumes basic calculus and linear algebra (each method is explained from scratch). Parts IV–VI assume Parts I–III.

**About the code in this course.** Examples are **modern, standard Fortran** (Fortran 2018, with a few 2023 features marked). They are compiled with `gfortran -std=f2018 -Wall -Wextra -fcheck=all`, which rejects non-standard extensions, warns about suspicious code and checks array bounds at run time. Every example is a single file: modules come first, then the main program.
