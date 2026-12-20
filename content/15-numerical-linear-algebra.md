---
title: Numerical Linear Algebra
part: Part III · I/O and Numerical Methods
focus: ★★★ Core
time: 10 h
summary: Matrix products and why loop order and blocking matter; solving A x = b by Gaussian elimination with partial pivoting (LU factorisation), forward and back substitution, determinants; norms, residuals and the condition number, illustrated with Hilbert matrices; Cholesky for symmetric positive definite matrices; tridiagonal systems with the Thomas algorithm; iterative solvers (Jacobi and conjugate gradient) for large sparse systems; eigenvalues by power iteration and by the Jacobi rotation method; when and how to call BLAS and LAPACK instead. Project: the normal modes of a chain of masses and springs, from the dynamical matrix to frequencies and mode shapes, checked against the analytic dispersion relation.
---

Most scientific computing ends in linear algebra: discretised differential equations become linear systems, quantum mechanics becomes eigenvalue problems, fitting becomes least squares. Fortran was designed for exactly this, and the libraries that every other language calls for linear algebra (BLAS and LAPACK) are written in it. This module builds the core algorithms yourself, so you know what they do and when they fail, then shows how to call the professional versions.

## 15.1 Matrix products and memory

`matmul(a, b)` computes the product, and `dot_product` the inner product. Writing the triple loop yourself teaches why loop order matters: Fortran stores matrices **column by column** (Module 5), so the innermost loop should run down a column.

```fortran fast
program loop_orders
    use, intrinsic :: iso_fortran_env, only: dp => real64, int64
    implicit none
    integer, parameter :: n = 400
    real(dp), allocatable :: a(:, :), b(:, :), c(:, :)
    integer :: i, j, k
    integer(int64) :: t0, t1, rate

    allocate (a(n, n), b(n, n), c(n, n))
    call random_number(a)
    call random_number(b)

    c = 0.0_dp
    call system_clock(t0, rate)
    do i = 1, n                     ! i-j-k: innermost loop runs along a row of a (stride n)
        do j = 1, n
            do k = 1, n
                c(i, j) = c(i, j) + a(i, k) * b(k, j)
            end do
        end do
    end do
    call system_clock(t1)
    print '(a, f8.3, a)', 'i-j-k loops : ', real(t1 - t0, dp) / rate, ' s'

    c = 0.0_dp
    call system_clock(t0)
    do j = 1, n                     ! j-k-i: innermost loop runs down columns (stride 1)
        do k = 1, n
            do i = 1, n
                c(i, j) = c(i, j) + a(i, k) * b(k, j)
            end do
        end do
    end do
    call system_clock(t1)
    print '(a, f8.3, a)', 'j-k-i loops : ', real(t1 - t0, dp) / rate, ' s'

    call system_clock(t0)
    c = matmul(a, b)
    call system_clock(t1)
    print '(a, f8.3, a)', 'matmul      : ', real(t1 - t0, dp) / rate, ' s'
end program loop_orders
```

(The `fast` flag compiles this block with `-O2` and without run-time checks, so the timings mean something.) The column-friendly order is typically two to several times faster, depending on the matrix size and the cache, and the intrinsic `matmul`, which gfortran implements with a blocked algorithm, is faster still. Optimised libraries go further with **blocking**: they work on small sub-matrices that fit in cache and reuse each loaded value many times, reaching a large fraction of the CPU's peak speed. Module 22 revisits this.

## 15.2 Gaussian elimination and LU factorisation

Gaussian elimination turns A x = b into an upper-triangular system by subtracting multiples of each row from the rows below it. Recording the multipliers gives the **LU factorisation** P A = L U, where L is unit lower-triangular, U upper-triangular, and P a permutation. Once A is factorised (O(n³) work), each new right-hand side costs only two triangular solves (O(n²)).

**Partial pivoting** is essential. Dividing by a small pivot amplifies rounding errors enormously, so at each step swap in the row with the largest entry in the current column. With pivoting, Gaussian elimination is backward stable in practice.

```fortran
module lu_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    !> In-place LU with partial pivoting: on exit a holds L (below the diagonal, unit diagonal
    !> implied) and U (on and above it); piv(k) is the row swapped with row k at step k.
    subroutine lu_factor(a, piv, info)
        real(dp), intent(inout) :: a(:, :)
        integer, intent(out) :: piv(:), info
        integer :: n, k, p
        real(dp) :: tmp(size(a, 2))
        n = size(a, 1)
        info = 0
        do k = 1, n
            p = k - 1 + maxloc(abs(a(k:, k)), dim=1)        ! pivot row: largest |a(i, k)|, i >= k
            piv(k) = p
            if (.not. abs(a(p, k)) > 0.0_dp) then          ! exactly singular
                info = k
                return
            end if
            if (p /= k) then
                tmp = a(k, :)
                a(k, :) = a(p, :)
                a(p, :) = tmp
            end if
            a(k + 1:, k) = a(k + 1:, k) / a(k, k)          ! multipliers: column k of L
            a(k + 1:, k + 1:) = a(k + 1:, k + 1:) &        ! rank-1 update of the trailing matrix
                - spread(a(k + 1:, k), 2, n - k) * spread(a(k, k + 1:), 1, n - k)
        end do
    end subroutine lu_factor

    !> Solve A x = b given the factorisation from lu_factor; b is overwritten with x.
    subroutine lu_solve(lu, piv, b)
        real(dp), intent(in) :: lu(:, :)
        integer, intent(in) :: piv(:)
        real(dp), intent(inout) :: b(:)
        integer :: n, k
        real(dp) :: t
        n = size(b)
        do k = 1, n                                         ! apply the row swaps to b
            t = b(k)
            b(k) = b(piv(k))
            b(piv(k)) = t
        end do
        do k = 2, n                                         ! forward substitution, L y = P b
            b(k) = b(k) - dot_product(lu(k, :k - 1), b(:k - 1))
        end do
        do k = n, 1, -1                                     ! back substitution, U x = y
            b(k) = (b(k) - dot_product(lu(k, k + 1:), b(k + 1:))) / lu(k, k)
        end do
    end subroutine lu_solve
end module lu_mod

program solve_system
    use lu_mod
    implicit none
    real(dp) :: a(3, 3), lu(3, 3), b(3), x(3)
    integer :: piv(3), info, k
    a = reshape([2.0_dp, 4.0_dp, -2.0_dp, &      ! column 1
                 1.0_dp, -6.0_dp, 7.0_dp, &      ! column 2
                 1.0_dp, 0.0_dp, 2.0_dp], [3, 3])
    b = [5.0_dp, -2.0_dp, 9.0_dp]
    lu = a
    call lu_factor(lu, piv, info)
    x = b
    call lu_solve(lu, piv, x)
    print '(a, 3f10.6)', 'x        = ', x
    print '(a, 3es10.2)', 'residual = ', matmul(a, x) - b
    print '(a, f10.4)', 'det(A)   = ', product([(lu(k, k), k = 1, 3)]) * (-1)**count(piv /= [1, 2, 3])
end program solve_system
```

The trailing update uses `spread` to form the outer product of column k of L and row k of U, a whole-array expression; a production code would use loops or BLAS (`dger`) to avoid the temporaries. The determinant is the product of U's diagonal, with a sign flip for each row swap.

## 15.3 Norms, residuals and the condition number

How accurate is a computed solution x̂? The **residual** r = b − A x̂ is cheap to compute and small for a backward stable method, but a small residual does **not** guarantee a small error. The link is the **condition number** κ(A) = ‖A‖ ‖A⁻¹‖:

‖x̂ − x‖ / ‖x‖ ≲ κ(A) · ‖r‖ / (‖A‖ ‖x̂‖)

In double precision, expect to lose about log₁₀ κ(A) digits (Module 14). The **Hilbert matrix** Hᵢⱼ = 1/(i + j − 1) is the classic example of an ill-conditioned matrix:

```fortran
module linsolve
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    function solve(a, b) result(x)                  ! Gaussian elimination with partial pivoting
        real(dp), intent(in) :: a(:, :), b(:)
        real(dp) :: x(size(b)), m(size(b), size(b) + 1)
        integer :: n, k, p, i
        n = size(b)
        m(:, :n) = a
        m(:, n + 1) = b
        do k = 1, n
            p = k - 1 + maxloc(abs(m(k:, k)), dim=1)
            m([k, p], :) = m([p, k], :)             ! swap rows with a vector subscript
            do i = k + 1, n
                m(i, k:) = m(i, k:) - m(i, k) / m(k, k) * m(k, k:)
            end do
        end do
        do k = n, 1, -1
            x(k) = (m(k, n + 1) - dot_product(m(k, k + 1:n), x(k + 1:))) / m(k, k)
        end do
    end function solve

    function hilbert(n) result(h)
        integer, intent(in) :: n
        real(dp) :: h(n, n)
        integer :: i, j
        do j = 1, n
            do i = 1, n
                h(i, j) = 1.0_dp / real(i + j - 1, dp)
            end do
        end do
    end function hilbert
end module linsolve

program hilbert_conditioning
    use linsolve
    implicit none
    integer :: n, i
    real(dp), allocatable :: h(:, :), x_true(:), b(:), x(:)
    print '(a)', '  n    rel. residual     rel. error   (cond(H) grows like e^(3.5 n))'
    do n = 2, 14, 2
        h = hilbert(n)
        x_true = [(1.0_dp, i = 1, n)]
        b = matmul(h, x_true)
        x = solve(h, b)
        print '(i3, 2es16.2)', n, norm2(b - matmul(h, x)) / norm2(b), &
              norm2(x - x_true) / norm2(x_true)
    end do
end program hilbert_conditioning
```

The residual stays at rounding level (about 10⁻¹⁶) for every n: elimination with pivoting is backward stable. But the error in x grows with the condition number, roughly 10^(1.5n): by n = 12 there are almost no correct digits left. No algorithm can do better in double precision, because the problem itself is ill-conditioned.

:::quiz single
A solver returns x̂ with relative residual ‖b − A x̂‖/‖b‖ = 10⁻¹⁵ for a matrix with κ(A) = 10¹⁰. What can you expect of the relative error in x̂?
- [ ] About 10⁻¹⁵, because the residual is tiny
- [x] Up to about 10⁻⁵: roughly 5 correct digits
- [ ] About 10¹⁰: the result is meaningless
- [ ] It can't be estimated without the exact solution
> The relative error is bounded by roughly κ times the relative residual: 10¹⁰ × 10⁻¹⁵ = 10⁻⁵. A small residual guarantees a small error only for a well-conditioned matrix.
:::

## 15.4 Special structure: Cholesky and tridiagonal systems

Exploiting structure saves work and improves stability:

- A **symmetric positive definite** (SPD) matrix (covariance matrices, stiffness matrices, Hamiltonians shifted to be positive) has a **Cholesky factorisation** A = L Lᵀ: half the work of LU, no pivoting needed, and the factorisation fails exactly when A isn't positive definite, which doubles as a test.
- A **tridiagonal** matrix (1-D finite differences, splines) can be solved in O(n) operations by the **Thomas algorithm**, a specialised Gaussian elimination.

:::exercise Cholesky factorisation
In a module `cholesky_mod`, write `subroutine cholesky(a, l, ok)`: for a symmetric positive definite `a(n, n)`, compute the lower-triangular `l` with `a = l lᵀ`, using

L_jj = √(A_jj − Σ_{k<j} L_jk²),  L_ij = (A_ij − Σ_{k<j} L_ik L_jk) / L_jj for i > j,

working column by column. Set `ok = .false.` (and stop) if any value under the square root is not positive. Entries above the diagonal of `l` must be zero.

```fortran starter
module cholesky_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine cholesky(a, l, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: l(:, :)
        logical, intent(out) :: ok
        l = a
        ok = .true.
    end subroutine cholesky
end module cholesky_mod
```

```fortran solution
module cholesky_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    subroutine cholesky(a, l, ok)
        real(dp), intent(in) :: a(:, :)
        real(dp), intent(out) :: l(:, :)
        logical, intent(out) :: ok
        integer :: n, i, j
        real(dp) :: d
        n = size(a, 1)
        l = 0.0_dp
        ok = .false.
        do j = 1, n
            d = a(j, j) - dot_product(l(j, :j - 1), l(j, :j - 1))
            if (.not. d > 0.0_dp) return                 ! not positive definite (also catches NaN)
            l(j, j) = sqrt(d)
            do i = j + 1, n
                l(i, j) = (a(i, j) - dot_product(l(i, :j - 1), l(j, :j - 1))) / l(j, j)
            end do
        end do
        ok = .true.
    end subroutine cholesky
end module cholesky_mod
```

```fortran tests
program test_cholesky
    use cholesky_mod
    use check_mod
    implicit none
    real(dp) :: a(3, 3), l(3, 3), expected(3, 3), b(2, 2), lb(2, 2)
    logical :: ok
    a = reshape([4.0_dp, 12.0_dp, -16.0_dp, 12.0_dp, 37.0_dp, -43.0_dp, -16.0_dp, -43.0_dp, 98.0_dp], [3, 3])
    expected = reshape([2.0_dp, 6.0_dp, -8.0_dp, 0.0_dp, 1.0_dp, 5.0_dp, 0.0_dp, 0.0_dp, 3.0_dp], [3, 3])
    call cholesky(a, l, ok)
    call check('factorisation succeeded', ok)
    call check_close('L matches the textbook example', l, expected, 1.0e-12_dp)
    call check_close('L L^T reproduces A', matmul(l, transpose(l)), a, 1.0e-12_dp)
    b = reshape([1.0_dp, 2.0_dp, 2.0_dp, 1.0_dp], [2, 2])         ! eigenvalues 3 and -1
    call cholesky(b, lb, ok)
    call check('indefinite matrix rejected', .not. ok)
    call check_done()
end program test_cholesky
```

**Line by line.** Column j needs only the columns of L to its left, so the algorithm fills L from left to right. `dot_product(l(j, :j - 1), l(j, :j - 1))` is the sum of squares in row j left of the diagonal; for j = 1 the section is empty and the dot product is 0. The diagonal value under the square root is positive for every j exactly when A is positive definite, so a non-positive value is a reliable test (the test `.not. d > 0` also rejects NaN). For [[1, 2], [2, 1]] the second step gives 1 − 4 = −3 and the factorisation stops. Row access `l(j, :)` is strided; a high-performance version would store Lᵀ or loop in a different order.
:::

:::exercise The Thomas algorithm
Write `function thomas(lower, diag, upper, rhs) result(x)` in a module `tridiag` that solves a tridiagonal system with sub-diagonal `lower(2:n)`, diagonal `diag(1:n)` and super-diagonal `upper(1:n-1)` (all arrays of length n; ignore `lower(1)` and `upper(n)`), without pivoting:

1. forward sweep: c′₁ = u₁/d₁, r′₁ = r₁/d₁; for i = 2..n: m = dᵢ − lᵢ c′ᵢ₋₁, c′ᵢ = uᵢ/m, r′ᵢ = (rᵢ − lᵢ r′ᵢ₋₁)/m;
2. back substitution: xₙ = r′ₙ, xᵢ = r′ᵢ − c′ᵢ xᵢ₊₁.

It's stable for diagonally dominant matrices (|dᵢ| ≥ |lᵢ| + |uᵢ|), which is the usual case.

```fortran starter
module tridiag
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function thomas(lower, diag, upper, rhs) result(x)
        real(dp), intent(in) :: lower(:), diag(:), upper(:), rhs(:)
        real(dp) :: x(size(rhs))
        x = rhs / diag + 0 * (lower + upper)
    end function thomas
end module tridiag
```

```fortran solution
module tridiag
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure function thomas(lower, diag, upper, rhs) result(x)
        real(dp), intent(in) :: lower(:), diag(:), upper(:), rhs(:)
        real(dp) :: x(size(rhs)), cp(size(rhs)), rp(size(rhs)), m
        integer :: i, n
        n = size(rhs)
        cp(1) = upper(1) / diag(1)
        rp(1) = rhs(1) / diag(1)
        do i = 2, n
            m = diag(i) - lower(i) * cp(i - 1)
            cp(i) = upper(i) / m                     ! upper(n) is ignored in the end: cp(n) is unused
            rp(i) = (rhs(i) - lower(i) * rp(i - 1)) / m
        end do
        x(n) = rp(n)
        do i = n - 1, 1, -1
            x(i) = rp(i) - cp(i) * x(i + 1)
        end do
    end function thomas
end module tridiag
```

```fortran tests
program test_thomas
    use tridiag
    use check_mod
    implicit none
    integer, parameter :: n = 50
    real(dp) :: lo(n), d(n), up(n), x_true(n), b(n), h, xs(n)
    integer :: i
    lo = -1.0_dp
    up = -1.0_dp
    d = 2.0_dp                                         ! the 1-D Laplacian: -u'' on a grid
    x_true = [(sin(real(i, dp)), i = 1, n)]
    b = d * x_true
    b(2:) = b(2:) + lo(2:) * x_true(:n - 1)
    b(:n - 1) = b(:n - 1) + up(:n - 1) * x_true(2:)
    call check_close('recovers a known solution', thomas(lo, d, up, b), x_true, 1.0e-10_dp)
    h = 1.0_dp / (n + 1)                               ! -u'' = 1, u(0) = u(1) = 0: u = x(1 - x)/2
    xs = [(i * h, i = 1, n)]
    call check_close('Poisson solution exact at nodes', thomas(lo, d, up, [(h**2, i = 1, n)]), &
                     xs * (1.0_dp - xs) / 2.0_dp, 1.0e-12_dp)
    call check_close('3x3 by hand', thomas([0.0_dp, 1.0_dp, 1.0_dp], [4.0_dp, 4.0_dp, 4.0_dp], &
                     [1.0_dp, 1.0_dp, 0.0_dp], [5.0_dp, 6.0_dp, 5.0_dp]), [1.0_dp, 1.0_dp, 1.0_dp], 1.0e-14_dp)
    call check_done()
end program test_thomas
```

**Line by line.** The forward sweep eliminates the sub-diagonal, storing the modified super-diagonal `cp` and right-hand side `rp`; the back substitution then needs one multiply-subtract per row. The whole solve is 8n operations, compared with about n³/3 for dense elimination: for n = 10⁶ unknowns, milliseconds instead of centuries. The second test solves the 1-D Poisson equation −u″ = 1 with the standard three-point stencil; because the exact solution is a quadratic, the finite-difference solution is exact at the grid points.
:::

## 15.5 Iterative solvers

For large **sparse** systems (millions of unknowns, a few non-zeros per row, as from 2-D and 3-D PDEs), factorisation fills in the zeros and becomes impossibly expensive. **Iterative methods** only need matrix-vector products:

- **Jacobi**: xᵢ ← (bᵢ − Σⱼ≠ᵢ aᵢⱼxⱼ)/aᵢᵢ. Simple and parallel, but slow; converges for diagonally dominant A.
- **Gauss–Seidel**: the same, using updated values immediately. About twice as fast as Jacobi.
- **Conjugate gradient (CG)**: for SPD matrices, the method of choice. In exact arithmetic it converges in at most n steps; in practice in O(√κ) iterations, and much faster with a good **preconditioner**.

```fortran
module cg_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    !> y = A x for the 2-D Laplacian (5-point stencil) on an m x m grid with zero boundaries.
    pure function laplacian(x, m) result(y)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: m
        real(dp) :: y(size(x)), u(0:m + 1, 0:m + 1)
        u = 0.0_dp
        u(1:m, 1:m) = reshape(x, [m, m])
        y = reshape(4.0_dp * u(1:m, 1:m) - u(0:m - 1, 1:m) - u(2:m + 1, 1:m) &
                    - u(1:m, 0:m - 1) - u(1:m, 2:m + 1), [m * m])
    end function laplacian

    subroutine conjugate_gradient(m, b, x, tol, iters)
        integer, intent(in) :: m
        real(dp), intent(in) :: b(:), tol
        real(dp), intent(out) :: x(:)
        integer, intent(out) :: iters
        real(dp), dimension(size(b)) :: r, p, ap
        real(dp) :: rr, rr_new, alpha
        x = 0.0_dp
        r = b                                   ! r = b - A x with x = 0
        p = r
        rr = dot_product(r, r)
        do iters = 1, size(b)
            ap = laplacian(p, m)
            alpha = rr / dot_product(p, ap)     ! step length along the search direction
            x = x + alpha * p
            r = r - alpha * ap
            rr_new = dot_product(r, r)
            if (sqrt(rr_new) < tol * norm2(b)) return
            p = r + (rr_new / rr) * p           ! new direction, A-conjugate to the old ones
            rr = rr_new
        end do
    end subroutine conjugate_gradient
end module cg_mod

program poisson_cg
    use cg_mod
    implicit none
    integer :: m, iters
    real(dp), allocatable :: b(:), x(:)
    print '(a)', '   grid    unknowns   CG iterations   residual'
    do m = 16, 128, 28
        allocate (b(m * m), x(m * m))
        b = 1.0_dp / real(m + 1, dp)**2         ! -laplace(u) = 1 on the unit square, scaled by h^2
        call conjugate_gradient(m, b, x, 1.0e-10_dp, iters)
        print '(i4, a, i4, i10, i14, es13.2)', m, ' x', m, m * m, iters, &
              norm2(b - laplacian(x, m)) / norm2(b)
        deallocate (b, x)
    end do
end program poisson_cg
```

The matrix is never stored: `laplacian` applies it with shifted array sections, exactly the "matrix-free" approach of large codes. The number of iterations grows like the grid size m (since κ ~ m²), so doubling the resolution doubles the iterations; preconditioners such as incomplete Cholesky or multigrid make it nearly constant.

## 15.6 Eigenvalues

- **Power iteration**: repeatedly apply A to a vector and normalise; it converges to the eigenvector of the eigenvalue largest in magnitude, at a rate |λ₂/λ₁| per step. Applied to (A − σI)⁻¹ (**inverse iteration**) it finds the eigenvalue closest to σ.
- **Jacobi's rotation method** for symmetric matrices: repeatedly zero the largest off-diagonal element with a plane rotation. Slow (O(n³) per sweep, several sweeps), but simple, very accurate, and it gives all eigenvalues and eigenvectors. The project uses it.
- **Production**: reduce to tridiagonal form with Householder reflections, then QR iteration or divide-and-conquer: LAPACK's `dsyev`/`dsyevd`, O(n³) with a small constant.

## 15.7 BLAS and LAPACK

For real work, call the libraries:

- **BLAS** (Basic Linear Algebra Subprograms): vector operations (level 1: `daxpy`, `ddot`), matrix-vector (level 2: `dgemv`), and matrix-matrix (level 3: `dgemm`). Optimised implementations (OpenBLAS, Intel MKL, BLIS, vendor libraries) reach close to the hardware's peak speed.
- **LAPACK**: linear systems (`dgesv`, `dposv` for SPD), least squares (`dgels`), eigenvalues (`dsyev`, `dgeev`), SVD (`dgesvd`), built on BLAS.

```fortran norun
program call_lapack                            ! compile with: gfortran prog.f90 -llapack -lblas
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    integer, parameter :: n = 3
    real(dp) :: a(n, n), b(n), w(n), work(64)
    integer :: ipiv(n), info
    a = reshape([4.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 4.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 4.0_dp], [n, n])
    b = [1.0_dp, 2.0_dp, 3.0_dp]
    call dgesv(n, 1, a, n, ipiv, b, n, info)          ! solve; a is overwritten by its LU factors
    print *, 'x =', b, ' info =', info
    a = reshape([4.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 4.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 4.0_dp], [n, n])
    call dsyev('V', 'U', n, a, n, w, work, size(work), info)   ! eigenvalues w, eigenvectors in a
    print *, 'eigenvalues =', w
end program call_lapack
```

The browser runner doesn't link LAPACK, so this example is for your own machine (`sudo apt install liblapack-dev`, or use MKL). Note the FORTRAN 77 interface: leading dimensions (`lda`), workspace arrays and an `info` code you must check. Module 8 showed how to declare explicit interfaces for such routines; the Fortran standard library (stdlib) and `lapack95` provide modern wrappers.

:::quiz multi
Which statements about solving linear systems are true?
- [x] Partial pivoting is needed even when the matrix is well conditioned
- [x] For a symmetric positive definite matrix, Cholesky needs about half the work of LU
- [ ] Inverting the matrix and multiplying by b is as accurate and fast as LU
- [x] Conjugate gradient needs only matrix-vector products, so the matrix never has to be stored
- [ ] The Thomas algorithm needs O(n²) operations
> Forming A⁻¹ costs about three times as much as LU and is less accurate; solve with the factorisation instead. The Thomas algorithm is O(n).
:::

## Challenge questions

**1.** Without pivoting, Gaussian elimination on [[10⁻²⁰, 1], [1, 1]] x = [1, 2] gives x ≈ [0, 1] instead of the correct [1, 1]. Explain what goes wrong and how pivoting fixes it.

:::answer Answer
The first pivot is 10⁻²⁰, so the multiplier for row 2 is 10²⁰, and the updated entries are 1 − 10²⁰ ≈ −10²⁰ and 2 − 10²⁰ ≈ −10²⁰: the original 1 and 2 are completely lost to rounding. Back substitution then gives x₂ = 1 (correct) but x₁ = (1 − x₂)/10⁻²⁰ = 0. With partial pivoting the rows are swapped first, the pivot is 1, the multiplier is 10⁻²⁰, nothing is lost, and the result is [1, 1] to full precision. The matrix itself is perfectly well conditioned; the failure is purely the algorithm's.
:::

**2.** Why do codes almost never compute A⁻¹ explicitly, even when the formula says x = A⁻¹ b?

:::answer Answer
Computing A⁻¹ takes about n³ operations (versus n³/3 for LU), and A⁻¹b then needs n² more, the same as two triangular solves with the LU factors. So it's roughly three times as much work for no benefit. It's also less accurate: the computed inverse is not backward stable in the same sense, and its errors are amplified when multiplied by b. For sparse A it's catastrophic: A⁻¹ is usually dense, so storing it is impossible. "Apply A⁻¹" should always be read as "solve with a factorisation".
:::

**3.** Conjugate gradient on the 2-D Poisson problem needs about twice as many iterations each time the grid spacing is halved. Why, and what changes this?

:::answer Answer
CG's iteration count grows like √κ. For the discrete Laplacian, κ ~ (4/π²)(1/h²), so √κ ~ 1/h: halving h doubles the iterations (and the number of unknowns grows 4× in 2-D, so total work grows 8×). A preconditioner M ≈ A that is cheap to invert reduces the effective condition number: incomplete Cholesky reduces the growth, and multigrid, which removes error components at all scales, makes the iteration count essentially independent of h, giving optimal O(n) total work.
:::

## Module project: normal modes of a mass–spring chain

**Goal.** N equal masses m are connected in a line by N + 1 equal springs k, with both ends fixed. For small oscillations, m ẍ = −K x, where K is the tridiagonal **stiffness matrix** (2k on the diagonal, −k off it). Normal modes x(t) = v cos ωt satisfy the eigenvalue problem K v = mω² v.

1. Build K and compute all eigenvalues and eigenvectors with the **Jacobi rotation method**.
2. Compare the frequencies with the exact dispersion relation ωₙ = 2√(k/m) sin(nπ / 2(N+1)).
3. Check that the eigenvectors are orthonormal and match the sine modes vᵢ ∝ sin(i n π/(N+1)).
4. Find the highest frequency independently by **power iteration** and the lowest by **inverse iteration** using the Thomas algorithm.
5. Add one heavy "impurity" mass and observe the localised mode it creates.

:::answer Full solution with line-by-line explanation
```fortran
module eigen_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    !> Cyclic Jacobi eigenvalue method for a real symmetric matrix.
    !> On exit: w = eigenvalues in ascending order, v(:, j) = eigenvector for w(j).
    subroutine jacobi_eigen(a_in, w, v, sweeps)
        real(dp), intent(in) :: a_in(:, :)
        real(dp), intent(out) :: w(:), v(:, :)
        integer, intent(out) :: sweeps
        real(dp) :: a(size(a_in, 1), size(a_in, 1)), off, theta, t, c, s, tmp(size(a_in, 1))
        integer :: n, p, q, i, j, k(1)
        n = size(a_in, 1)
        a = a_in
        v = 0.0_dp
        do i = 1, n
            v(i, i) = 1.0_dp
        end do
        do sweeps = 1, 50
            off = sqrt(sum([((a(i, j)**2, i = 1, j - 1), j = 2, n)]))   ! upper triangle only
            if (off < 1.0e-14_dp * sqrt(sum(a**2))) exit
            do p = 1, n - 1
                do q = p + 1, n
                    if (.not. abs(a(p, q)) > 0.0_dp) cycle
                    theta = (a(q, q) - a(p, p)) / (2.0_dp * a(p, q))
                    t = sign(1.0_dp, theta) / (abs(theta) + sqrt(theta**2 + 1.0_dp))   ! tan of the angle
                    c = 1.0_dp / sqrt(t**2 + 1.0_dp)
                    s = t * c
                    tmp = c * a(:, p) - s * a(:, q)          ! A <- A J (columns p and q)
                    a(:, q) = s * a(:, p) + c * a(:, q)
                    a(:, p) = tmp
                    tmp = c * a(p, :) - s * a(q, :)          ! A <- J^T A (rows p and q)
                    a(q, :) = s * a(p, :) + c * a(q, :)
                    a(p, :) = tmp
                    tmp = c * v(:, p) - s * v(:, q)          ! accumulate the eigenvectors
                    v(:, q) = s * v(:, p) + c * v(:, q)
                    v(:, p) = tmp
                end do
            end do
        end do
        w = [(a(i, i), i = 1, n)]
        do i = 1, n - 1                                       ! selection sort, swapping vectors too
            k = minloc(w(i:)) + i - 1
            if (k(1) /= i) then
                w([i, k(1)]) = w([k(1), i])
                v(:, [i, k(1)]) = v(:, [k(1), i])
            end if
        end do
    end subroutine jacobi_eigen

    pure function thomas(lower, diag, upper, rhs) result(x)
        real(dp), intent(in) :: lower(:), diag(:), upper(:), rhs(:)
        real(dp) :: x(size(rhs)), cp(size(rhs)), rp(size(rhs)), m
        integer :: i, n
        n = size(rhs)
        cp(1) = upper(1) / diag(1)
        rp(1) = rhs(1) / diag(1)
        do i = 2, n
            m = diag(i) - lower(i) * cp(i - 1)
            cp(i) = upper(i) / m
            rp(i) = (rhs(i) - lower(i) * rp(i - 1)) / m
        end do
        x(n) = rp(n)
        do i = n - 1, 1, -1
            x(i) = rp(i) - cp(i) * x(i + 1)
        end do
    end function thomas
end module eigen_mod

program spring_chain
    use eigen_mod
    implicit none
    integer, parameter :: n = 12
    real(dp), parameter :: k_spring = 1.0_dp, mass = 1.0_dp, pi = acos(-1.0_dp)
    real(dp) :: kmat(n, n), w(n), v(n, n), omega_exact, mode(n), x(n), lambda, masses(n), dmat(n, n)
    real(dp) :: lo(n), di(n), up(n), max_err
    integer :: i, j, sweeps, it

    kmat = 0.0_dp                                    ! stiffness matrix: 2k on the diagonal, -k beside it
    do i = 1, n
        kmat(i, i) = 2.0_dp * k_spring
    end do
    do i = 1, n - 1
        kmat(i + 1, i) = -k_spring
        kmat(i, i + 1) = -k_spring
    end do

    call jacobi_eigen(kmat / mass, w, v, sweeps)
    print '(a, i0, a)', 'Jacobi converged in ', sweeps, ' sweeps'
    print '(a)', '  mode    omega (Jacobi)    omega (exact)    difference'
    max_err = 0.0_dp
    do j = 1, n
        omega_exact = 2.0_dp * sqrt(k_spring / mass) * sin(j * pi / (2.0_dp * (n + 1)))
        print '(i5, 2f17.12, es13.2)', j, sqrt(w(j)), omega_exact, sqrt(w(j)) - omega_exact
        mode = [(sin(i * j * pi / (n + 1)), i = 1, n)]
        mode = mode / norm2(mode)
        max_err = max(max_err, min(norm2(v(:, j) - mode), norm2(v(:, j) + mode)))   ! sign is arbitrary
    end do
    print '(a, es9.2)', 'largest deviation of eigenvectors from sine modes: ', max_err
    dmat = matmul(transpose(v), v)
    do i = 1, n
        dmat(i, i) = dmat(i, i) - 1.0_dp
    end do
    print '(a, es9.2)', 'orthonormality ||V^T V - I||:                    ', sqrt(sum(dmat**2))

    ! --- power iteration: largest eigenvalue
    x = [(real(mod(i, 3), dp) + 0.5_dp, i = 1, n)]
    do it = 1, 2000
        x = matmul(kmat, x) / mass
        lambda = norm2(x)
        x = x / lambda
    end do
    print '(/, a, f15.12, a, f15.12)', 'power iteration:   omega_max = ', sqrt(lambda), '   Jacobi: ', sqrt(w(n))

    ! --- inverse iteration: smallest eigenvalue, each step a tridiagonal solve
    lo = -k_spring / mass
    up = -k_spring / mass
    di = 2.0_dp * k_spring / mass
    x = 1.0_dp
    do it = 1, 50
        x = thomas(lo, di, up, x)
        x = x / norm2(x)
    end do
    lambda = dot_product(x, matmul(kmat / mass, x))         ! Rayleigh quotient
    print '(a, f15.12, a, f15.12)', 'inverse iteration: omega_min = ', sqrt(lambda), '   Jacobi: ', sqrt(w(1))

    ! --- a light impurity in the middle: generalised problem K v = omega^2 M v
    masses = mass
    masses(n / 2) = 0.2_dp * mass
    do j = 1, n                                              ! symmetric form M^(-1/2) K M^(-1/2)
        do i = 1, n
            dmat(i, j) = kmat(i, j) / sqrt(masses(i) * masses(j))
        end do
    end do
    call jacobi_eigen(dmat, w, v, sweeps)
    print '(/, a)', 'with a 5x lighter mass at site 6, the highest mode is localised on it:'
    mode = v(:, n) / sqrt(masses)                            ! back to displacements
    mode = mode / maxval(abs(mode))
    print '(a, f8.5, a)', '  omega_max = ', sqrt(w(n)), '   (above the band edge 2)'
    print '(a, 12f6.2)', '  shape     = ', mode
end program spring_chain
```

**The physics.** Each mass feels −k(xᵢ − xᵢ₋₁) − k(xᵢ − xᵢ₊₁), giving the tridiagonal K. Dividing by m gives the **dynamical matrix**, whose eigenvalues are ω². For a uniform chain with fixed ends, the exact frequencies are ωₙ = 2√(k/m) sin(nπ/2(N+1)), the same dispersion relation as acoustic phonons in a 1-D crystal, and the modes are standing sine waves.

**Jacobi's method.** Each rotation J(p, q, θ) is chosen to zero a(p, q). The tangent t is the smaller root of t² + 2θt − 1 = 0, which keeps the rotation angle below π/4 and makes the method stable. Applying J to columns then rows keeps A symmetric, and accumulating the rotations in V gives the eigenvectors. Each sweep visits every off-diagonal pair; convergence is quadratic, and for n = 12 it takes about 6 sweeps. The frequencies agree with the exact formula to about 10⁻¹⁵. The convergence test sums the squares of the off-diagonal elements directly. Computing it as ‖A‖² minus the sum of the squared diagonal would be shorter, but those two numbers become nearly equal as A approaches diagonal form: a catastrophic cancellation (Module 14) that makes the test stop too early, leaving eigenvectors accurate only to about 10⁻⁸.

**Checks.** Eigenvectors are determined only up to sign, so each is compared with both ±(sine mode). `V^T V = I` checks orthonormality to rounding level.

**Power and inverse iteration.** Power iteration converges to the highest mode at the rate |λₙ₋₁/λₙ| per step, which is close to 1 here (the top two frequencies are close), so it needs many iterations. Inverse iteration applies (K/m)⁻¹ by solving a tridiagonal system each step, O(n) work, and converges quickly to the lowest mode; the **Rayleigh quotient** xᵀAx/xᵀx then gives its eigenvalue to double the accuracy of the vector.

**The impurity.** With unequal masses the problem is K v = ω²M v, a *generalised* eigenproblem. Substituting v = M^(−1/2) u turns it into the symmetric standard problem M^(−1/2) K M^(−1/2) u = ω² u. A light mass can vibrate faster than any mode of the perfect chain allows: its highest frequency rises above the band edge ω = 2√(k/m), and the mode decays exponentially away from the impurity (each neighbour moves with opposite sign and smaller amplitude). This is a **localised mode**, as for light impurity atoms in crystals; a heavy impurity, by contrast, only perturbs the extended modes.

**Extensions.** Use periodic boundary conditions (a ring: K becomes circulant and the modes are travelling waves); alternate two masses to see the acoustic and optical branches and the gap between them; time-evolve an initial displacement by superposing modes and compare with a direct Verlet integration (Module 10).
:::
