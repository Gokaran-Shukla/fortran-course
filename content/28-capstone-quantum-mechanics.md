---
title: "Capstone: Quantum Mechanics and Band Structures"
part: Part VI · Capstones and Practice
focus: ★★★ Core
time: 12 h
summary: Computational quantum mechanics from first principles. The time-independent Schrödinger equation discretised by finite differences, which turns it into a symmetric tridiagonal eigenvalue problem; eigenvalues by Sturm-sequence bisection; the particle in a box and the harmonic oscillator compared with exact results; tight-binding models of solids, Bloch's theorem and the Bloch Hamiltonian H(k); the 1-D chain and graphene with its Dirac cones; band structures along high-symmetry paths and densities of states by Brillouin-zone sampling. Project: the band structure and density of states of the kagome lattice, with its flat band and Dirac points, computed by diagonalising the Bloch Hamiltonian at thousands of k-points.
---

Quantum mechanics turns physics into linear algebra: energies are eigenvalues, states are eigenvectors, and the Hamiltonian is a matrix once space is discretised or a basis is chosen. Electronic-structure codes (VASP, Quantum ESPRESSO, CASTEP, Wannier90, SIESTA) are built from this idea and are largely written in Fortran. This capstone works through the essential steps: discretising the Schrödinger equation, finding eigenvalues efficiently, and computing band structures of crystals with tight-binding models.

## 28.1 The Schrödinger equation on a grid

In one dimension, in units where ħ = m = 1,

−½ ψ″(x) + V(x) ψ(x) = E ψ(x).

On a grid xᵢ = x₀ + ih with ψ = 0 at the ends, the second derivative becomes the three-point stencil (Module 27), and the equation becomes a matrix eigenvalue problem H ψ = E ψ with a **symmetric tridiagonal** H:

Hᵢᵢ = 1/h² + V(xᵢ),  Hᵢ,ᵢ±₁ = −1/(2h²).

The lowest eigenvalues approximate the bound-state energies with an error O(h²). Tridiagonal structure makes these problems cheap: we never need the full matrix.

## 28.2 Eigenvalues by Sturm sequences and bisection

For a symmetric tridiagonal matrix with diagonal d and off-diagonal e, the number of eigenvalues **below** a value x equals the number of **negative pivots** in the LDLᵀ factorisation of H − xI, computed by the recurrence

q₁ = d₁ − x,  qᵢ = (dᵢ − x) − eᵢ₋₁² / qᵢ₋₁.

(This is **Sylvester's law of inertia**; the sequence of qᵢ is related to a **Sturm sequence**.) Counting is O(n), so the k-th eigenvalue can be found by **bisection** on x: if count(x) ≥ k, the k-th eigenvalue is below x. Each eigenvalue is found independently, to any accuracy, with guaranteed convergence; LAPACK's `dstebz` uses this method.

:::exercise The harmonic oscillator by Sturm bisection
In a module `sturm`, write:

- `integer function count_below(d, e, x)`: the number of eigenvalues of the symmetric tridiagonal matrix (diagonal `d(1:n)`, off-diagonal `e(1:n-1)`) that are less than x, by counting negative qᵢ in the recurrence above (if some qᵢ is exactly 0, replace it by a tiny number such as `-epsilon(x) * (abs(e(i-1)) + 1)` to avoid division by zero);
- `real(dp) function kth_eigenvalue(d, e, k, lo, hi)`: the k-th smallest eigenvalue, by bisection between `lo` and `hi` until the interval is narrower than 10⁻¹².

The tests build the finite-difference Hamiltonian of the harmonic oscillator V = x²/2 on [−8, 8] and expect the exact energies n + ½.

```fortran starter
module sturm
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure integer function count_below(d, e, x)
        real(dp), intent(in) :: d(:), e(:), x
        count_below = count(d < x) + 0 * size(e)
    end function count_below

    pure real(dp) function kth_eigenvalue(d, e, k, lo, hi)
        real(dp), intent(in) :: d(:), e(:), lo, hi
        integer, intent(in) :: k
        kth_eigenvalue = 0.5_dp * (lo + hi) + 0 * k + 0 * (size(d) + size(e))
    end function kth_eigenvalue
end module sturm
```

```fortran solution
module sturm
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure integer function count_below(d, e, x)
        real(dp), intent(in) :: d(:), e(:), x
        real(dp) :: q
        integer :: i
        count_below = 0
        q = d(1) - x
        if (q < 0.0_dp) count_below = 1
        do i = 2, size(d)
            if (.not. abs(q) > 0.0_dp) q = -epsilon(x) * (abs(e(i - 1)) + 1.0_dp)   ! avoid dividing by 0
            q = (d(i) - x) - e(i - 1)**2 / q
            if (q < 0.0_dp) count_below = count_below + 1
        end do
    end function count_below

    pure real(dp) function kth_eigenvalue(d, e, k, lo, hi)
        real(dp), intent(in) :: d(:), e(:), lo, hi
        integer, intent(in) :: k
        real(dp) :: a, b, m
        a = lo
        b = hi
        do while (b - a > 1.0e-12_dp)
            m = 0.5_dp * (a + b)
            if (count_below(d, e, m) >= k) then           ! at least k eigenvalues below m
                b = m
            else
                a = m
            end if
        end do
        kth_eigenvalue = 0.5_dp * (a + b)
    end function kth_eigenvalue
end module sturm
```

```fortran tests
program test_sturm
    use sturm
    use check_mod
    implicit none
    integer, parameter :: n = 1599
    real(dp) :: d(n), e(n - 1), h, x
    integer :: i
    h = 16.0_dp / (n + 1)
    do i = 1, n
        x = -8.0_dp + i * h
        d(i) = 1.0_dp / h**2 + 0.5_dp * x**2                ! kinetic + potential
    end do
    e = -0.5_dp / h**2
    call check_eq('3 eigenvalues below E = 3', count_below(d, e, 3.0_dp), 3)
    call check_close('ground state 1/2', kth_eigenvalue(d, e, 1, 0.0_dp, 10.0_dp), 0.5_dp, 1.0e-4_dp)
    call check_close('first excited state 3/2', kth_eigenvalue(d, e, 2, 0.0_dp, 10.0_dp), 1.5_dp, 1.0e-4_dp)
    call check_close('state n = 5: 11/2', kth_eigenvalue(d, e, 6, 0.0_dp, 10.0_dp), 5.5_dp, 1.0e-3_dp)
    call check_done()
end program test_sturm
```

**Line by line.** `count_below` runs the pivot recurrence of the LDLᵀ factorisation of H − xI and counts negative pivots; by Sylvester's law of inertia that's the number of eigenvalues below x. A pivot that is exactly zero would cause a division by zero, so it's nudged to a tiny negative value, which doesn't change the count. `kth_eigenvalue` keeps the invariant "the k-th eigenvalue lies in [a, b]" and halves the interval about 40 times to reach 10⁻¹². With 1599 grid points on [−8, 8] (h = 0.01), the computed energies match n + ½ to about 10⁻⁵: the finite-difference error h²·(something) is tiny, and the wall at ±8 is far enough away that the low-lying states don't feel it.
:::

## 28.3 Tight-binding models and Bloch's theorem

In a crystal, a natural basis is one atomic-like orbital per site. The **tight-binding** Hamiltonian has on-site energies εᵢ and **hopping** amplitudes −t between neighbouring sites:

H = Σᵢ εᵢ |i⟩⟨i| − t Σ⟨ij⟩ (|i⟩⟨j| + |j⟩⟨i|).

For an infinite periodic lattice, **Bloch's theorem** says eigenstates can be labelled by a wavevector k in the Brillouin zone, with ψ(r + R) = e^{ik·R} ψ(r) for every lattice vector R. The infinite problem decomposes into one small matrix per k, the **Bloch Hamiltonian** H(k), whose size is the number of orbitals per unit cell:

H_αβ(k) = Σ_R t_αβ(R) e^{ik·R},

summing over hoppings from orbital β in the home cell to orbital α in cell R. Its eigenvalues as functions of k are the **bands** Eₙ(k).

- **1-D chain**, one site per cell, spacing a: H(k) = −2t cos(ka), a single cosine band of width 4t.
- **Graphene**: honeycomb lattice, two sites (A and B) per cell. H(k) = [[0, −t f(k)], [−t f*(k), 0]] with f(k) = 1 + e^{ik·a₁} + e^{ik·a₂}, so E±(k) = ±t|f(k)|. At the corners K of the hexagonal Brillouin zone f = 0: the two bands touch in linear **Dirac cones**, which give graphene its remarkable electronic properties.

:::exercise Graphene's band structure
With lattice vectors a₁ = (3/2, √3/2) and a₂ = (3/2, −√3/2) (carbon–carbon distance 1), write in a module `graphene`:

- `pure function f_k(kx, ky)` returning the complex number f(k) = 1 + e^{ik·a₁} + e^{ik·a₂};
- `pure function bands(kx, ky, t)` returning the two band energies [−t|f|, +t|f|] as a real array of size 2.

The tests check the band energies at Γ = (0, 0) (±3t), at the Dirac point K = (2π/3, 2π/(3√3)) (zero) and at M = (2π/3, 0) (±t), and the particle–hole symmetry of the spectrum.

```fortran starter
module graphene
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
contains
    pure complex(dp) function f_k(kx, ky)
        real(dp), intent(in) :: kx, ky
        f_k = cmplx(1.0_dp + kx + ky, 0.0_dp, dp)
    end function f_k

    pure function bands(kx, ky, t) result(e)
        real(dp), intent(in) :: kx, ky, t
        real(dp) :: e(2)
        e = [-t, t] * real(f_k(kx, ky), dp)
    end function bands
end module graphene
```

```fortran solution
module graphene
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: a1(2) = [1.5_dp, sqrt(3.0_dp) / 2.0_dp], a2(2) = [1.5_dp, -sqrt(3.0_dp) / 2.0_dp]
contains
    pure complex(dp) function f_k(kx, ky)
        real(dp), intent(in) :: kx, ky
        complex(dp), parameter :: i = (0.0_dp, 1.0_dp)
        f_k = 1.0_dp + exp(i * (kx * a1(1) + ky * a1(2))) + exp(i * (kx * a2(1) + ky * a2(2)))
    end function f_k

    pure function bands(kx, ky, t) result(e)
        real(dp), intent(in) :: kx, ky, t
        real(dp) :: e(2)
        e = [-t, t] * abs(f_k(kx, ky))
    end function bands
end module graphene
```

```fortran tests
program test_graphene
    use graphene
    use check_mod
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), t = 2.7_dp
    real(dp) :: e(2), kx, ky
    e = bands(0.0_dp, 0.0_dp, t)
    call check_close('Gamma: -3t, +3t', e, [-3.0_dp * t, 3.0_dp * t], 1.0e-12_dp)
    e = bands(2.0_dp * pi / 3.0_dp, 2.0_dp * pi / (3.0_dp * sqrt(3.0_dp)), t)
    call check_close('Dirac point K: bands touch at 0', e, [0.0_dp, 0.0_dp], 1.0e-12_dp)
    e = bands(2.0_dp * pi / 3.0_dp, 0.0_dp, t)
    call check_close('M point: -t, +t', e, [-t, t], 1.0e-12_dp)
    kx = 0.37_dp
    ky = -1.21_dp
    e = bands(kx, ky, t)
    call check_close('particle-hole symmetry', e(1) + e(2), 0.0_dp, 1.0e-14_dp)
    call check_close('periodicity under a reciprocal vector', abs(f_k(kx + 2 * pi / 3, ky + 2 * pi / sqrt(3.0_dp))), &
                     abs(f_k(kx, ky)), 1.0e-12_dp)
    call check_done()
end program test_graphene
```

**Line by line.** Each A atom has three B neighbours, in the same cell and in the cells displaced by a₁ and a₂ (with this choice of unit cell), giving the three terms of f(k), each with its Bloch phase e^{ik·R}. Complex exponentials of `complex(dp)` arguments are intrinsic. The 2 × 2 Hamiltonian has zero diagonal, so its eigenvalues are ±t|f|; no eigensolver is needed. At Γ all three phases are 1 (f = 3, bands at ±3t, the band edges); at K the three phases are the cube roots of unity, which sum to zero: the Dirac point. The last test checks that f is periodic in k with the reciprocal lattice vector b₁ = (2π/3, 2π/√3), as Bloch's theorem requires.
:::

:::quiz single
A crystal has 3 atoms per unit cell, each contributing one s orbital and three p orbitals to a tight-binding model. How many bands does it have, and how many k-points does that number depend on?
- [ ] 3 bands, more with more k-points
- [x] 12 bands, independent of the k-point sampling
- [ ] 4 bands, one per orbital type
- [ ] As many bands as k-points sampled
> H(k) has one row per orbital in the unit cell: 3 × (1 + 3) = 12, so 12 eigenvalues, i.e. 12 bands, at every k. Sampling more k-points traces the same bands more finely.
:::

## 28.4 Band structures and densities of states

Two standard ways to look at Eₙ(k):

- a **band structure plot**: the eigenvalues along a path through high-symmetry points of the Brillouin zone (for hexagonal lattices Γ → K → M → Γ), which shows band gaps, crossings, Dirac points and flat bands;
- the **density of states** g(E) = Σₙ ∫ δ(E − Eₙ(k)) dk/V_BZ: sample k on a uniform grid over the Brillouin zone, diagonalise H(k) at each point, and histogram the eigenvalues (with a small broadening). It shows where states are concentrated, van Hove singularities (logarithmic peaks from saddle points), and the delta-function peak of a flat band.

For each k the matrix H(k) is small (here 2 × 2 or 3 × 3; in real materials tens to hundreds), and every k-point is independent: the problem is embarrassingly parallel, ideal for OpenMP or MPI (Modules 23 and 25). For real symmetric H(k) the Jacobi method of Module 15 suffices; complex Hermitian matrices need LAPACK's `zheev`.

:::quiz multi
Which statements about tight-binding band structures are correct?
- [x] Bloch's theorem reduces the infinite crystal to one small matrix H(k) per wavevector
- [x] The size of H(k) is the number of orbitals per unit cell
- [ ] The number of bands depends on the number of k-points sampled
- [x] A band with the same energy at every k (a flat band) gives a delta-function peak in the density of states
- [ ] At graphene's Dirac points the two bands are separated by a gap of 2t
> The number of bands equals the size of H(k); more k-points only sample the same bands more finely. At the Dirac points of (pristine) graphene the bands touch: no gap.
:::

## Challenge questions

**1.** The finite-difference energies of the harmonic oscillator are accurate for the lowest states but become increasingly wrong for high states, even on a fine grid. Why?

:::answer Answer
Two effects. Higher states oscillate faster (more nodes), so a fixed grid spacing h resolves them less well; the O(h²) error grows like (kh)² where k is the local wavenumber. And higher states extend further, so the hard walls of the finite box [−L, L] (ψ = 0 at the ends) eventually confine them: once the classical turning point √(2E) approaches L, the states feel the box and their energies rise towards those of a particle in a box. Both the box and the grid must grow to resolve higher states.
:::

**2.** How many k-points do you need to compute the density of states accurately, and what does the broadening do?

:::answer Answer
The DOS is an integral over the Brillouin zone of delta functions; with a finite grid it becomes a histogram of discrete eigenvalues that is noisy unless the bins contain many eigenvalues. Spreading each eigenvalue with a Gaussian or Lorentzian of width σ smooths the histogram; the k-grid must be fine enough that the energy spacing between neighbouring k-points (≈ |∇E|·Δk) is smaller than σ, otherwise spurious oscillations appear. Smaller σ resolves sharper features (van Hove peaks, band edges) but needs more k-points; in 2-D, grids of 100 × 100 to 1000 × 1000 are typical. The tetrahedron method interpolates bands between k-points and converges much faster.
:::

**3.** Why is the Bloch Hamiltonian of the kagome lattice with real nearest-neighbour hopping a real symmetric matrix, while graphene's is complex Hermitian?

:::answer Answer
It depends on the choice of gauge (where the orbitals are placed in the Bloch phases). If the phase factors use the actual positions of the sites (e^{ik·(rⱼ − rᵢ)}) and every site has its neighbours symmetrically placed at ±δ, the two hoppings combine into e^{ik·δ} + e^{−ik·δ} = 2cos(k·δ), a real number. In the kagome lattice each pair of sublattices is connected by exactly such a pair of bonds, so H(k) is real symmetric. In graphene each A site has three B neighbours that are not paired by inversion through the site, so f(k) remains complex in any gauge. The eigenvalues are the same in every gauge; only the eigenvectors' phases change.
:::

## Module project: the kagome lattice

**Goal.** The kagome lattice (corner-sharing triangles) has three sites per unit cell and, with nearest-neighbour hopping, one of the most striking band structures in condensed-matter physics: a perfectly **flat band**, **Dirac points**, and **van Hove singularities**. Kagome metals (such as CsV₃Sb₅, FeSn and Mn₃Sn) are studied intensively because of these features. With lattice vectors a₁ = (1, 0), a₂ = (½, √3/2) and sites A = 0, B = a₁/2, C = a₂/2 (nearest-neighbour distance ½), the Bloch Hamiltonian for hopping −t is the real symmetric 3 × 3 matrix

H(k) = −2t [[0, cos k₁, cos k₂], [cos k₁, 0, cos k₃], [cos k₂, cos k₃, 0]],

with k₁ = k·a₁/2, k₂ = k·a₂/2, k₃ = k·(a₂ − a₁)/2. Write a program that:

1. diagonalises H(k) with the Jacobi method along the path Γ → K → M → Γ and prints the band structure;
2. verifies the flat band (same energy at every k) and the Dirac point at K;
3. computes the density of states on a 300 × 300 grid of the Brillouin zone with Gaussian broadening, and checks that the flat band holds exactly one third of the states;
4. prints an ASCII plot of the DOS.

:::answer Full solution with line-by-line explanation
```fortran fast
module kagome
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    real(dp), parameter :: pi = acos(-1.0_dp), s3 = sqrt(3.0_dp)
    real(dp), parameter :: a1(2) = [1.0_dp, 0.0_dp], a2(2) = [0.5_dp, s3 / 2.0_dp]
contains
    pure function bloch_h(k, t) result(h)
        real(dp), intent(in) :: k(2), t
        real(dp) :: h(3, 3), c1, c2, c3
        c1 = cos(dot_product(k, a1) / 2.0_dp)
        c2 = cos(dot_product(k, a2) / 2.0_dp)
        c3 = cos(dot_product(k, a2 - a1) / 2.0_dp)
        h = -2.0_dp * t * reshape([0.0_dp, c1, c2, c1, 0.0_dp, c3, c2, c3, 0.0_dp], [3, 3])
    end function bloch_h

    !> Eigenvalues (ascending) of a real symmetric matrix by cyclic Jacobi rotations (Module 15).
    pure function eigvals_sym(a_in) result(w)
        real(dp), intent(in) :: a_in(:, :)
        real(dp) :: w(size(a_in, 1)), a(size(a_in, 1), size(a_in, 1)), theta, t, c, s, tmp(size(a_in, 1))
        integer :: n, p, q, sweep, i, j
        real(dp) :: off, tmin
        n = size(a_in, 1)
        a = a_in
        do sweep = 1, 30
            off = sum([((a(i, j)**2, i = 1, j - 1), j = 2, n)])
            if (off < 1.0e-30_dp) exit
            do p = 1, n - 1
                do q = p + 1, n
                    if (.not. abs(a(p, q)) > 0.0_dp) cycle
                    theta = (a(q, q) - a(p, p)) / (2.0_dp * a(p, q))
                    t = sign(1.0_dp, theta) / (abs(theta) + sqrt(theta**2 + 1.0_dp))
                    c = 1.0_dp / sqrt(t**2 + 1.0_dp)
                    s = t * c
                    tmp = c * a(:, p) - s * a(:, q)
                    a(:, q) = s * a(:, p) + c * a(:, q)
                    a(:, p) = tmp
                    tmp = c * a(p, :) - s * a(q, :)
                    a(q, :) = s * a(p, :) + c * a(q, :)
                    a(p, :) = tmp
                end do
            end do
        end do
        w = [(a(i, i), i = 1, n)]
        do i = 1, n - 1                                    ! sort ascending (n is tiny)
            do j = i + 1, n
                if (w(j) < w(i)) then
                    tmin = w(i)
                    w(i) = w(j)
                    w(j) = tmin
                end if
            end do
        end do
    end function eigvals_sym
end module kagome

program kagome_bands
    use kagome
    implicit none
    real(dp), parameter :: t = 1.0_dp, sigma = 0.04_dp
    integer, parameter :: nk = 300, n_path = 30, n_e = 69
    real(dp) :: gam(2), kpt(2), mpt(2), k(2), w(3), b1(2), b2(2), flat_dev, emin, emax, e, de
    real(dp) :: dos(n_e), e_grid(n_e), flat_weight, total
    real(dp), allocatable :: all_e(:)
    integer :: i, j, seg, m, nbar
    character(len=50) :: bar

    gam = [0.0_dp, 0.0_dp]
    kpt = [4.0_dp * pi / 3.0_dp, 0.0_dp]                 ! a corner of the hexagonal zone
    mpt = [pi, pi / s3]                                    ! the middle of an edge

    ! --- 1 and 2. band structure along Gamma -> K -> M -> Gamma
    print '(a)', 'band structure (t = 1):        E1        E2        E3'
    flat_dev = 0.0_dp
    do seg = 1, 3
        do i = 0, n_path - 1
            select case (seg)
            case (1)
                k = gam + (kpt - gam) * i / n_path
            case (2)
                k = kpt + (mpt - kpt) * i / n_path
            case default
                k = mpt + (gam - mpt) * i / n_path
            end select
            w = eigvals_sym(bloch_h(k, t))
            flat_dev = max(flat_dev, abs(w(3) - 2.0_dp * t))
            if (mod(i, 10) == 0) then
                print '(a, 2f8.4, a, 3f10.5)', '  k = (', k, ')  ', w
            end if
        end do
    end do
    w = eigvals_sym(bloch_h(kpt, t))
    print '(a, es9.2)', 'max deviation of the top band from E = 2t along the path: ', flat_dev
    print '(a, 3f10.6)', 'at K: ', w
    print '(a, es9.2)', 'Dirac point: |E1 - E2| at K = ', abs(w(2) - w(1))

    ! --- 3. density of states from a uniform grid over the Brillouin zone
    b1 = 2.0_dp * pi * [1.0_dp, -1.0_dp / s3]              ! reciprocal lattice vectors: a_i . b_j = 2 pi delta_ij
    b2 = 2.0_dp * pi * [0.0_dp, 2.0_dp / s3]
    allocate (all_e(3 * nk * nk))
    m = 0
    do j = 0, nk - 1
        do i = 0, nk - 1
            k = (i + 0.5_dp) / nk * b1 + (j + 0.5_dp) / nk * b2
            all_e(m + 1:m + 3) = eigvals_sym(bloch_h(k, t))
            m = m + 3
        end do
    end do
    emin = -4.4_dp                                         ! a grid with step 0.1 that contains -2, -1, 0, 2
    emax = 2.4_dp
    de = (emax - emin) / (n_e - 1)
    e_grid = [(emin + (i - 1) * de, i = 1, n_e)]
    do i = 1, n_e
        dos(i) = sum(exp(-0.5_dp * ((e_grid(i) - all_e) / sigma)**2)) / (sigma * sqrt(2.0_dp * pi) * nk * nk)
    end do
    flat_weight = count(abs(all_e - 2.0_dp * t) < 1.0e-9_dp) / real(size(all_e), dp)
    total = sum(dos) * de
    print '(/, a, f6.3, a, f8.4, a)', 'integrated DOS = ', total, ' (3 bands), flat-band fraction = ', &
          flat_weight, ' (exactly 1/3)'
    print '(a, f7.3, a, f7.3)', 'band range: ', minval(all_e), ' to ', maxval(all_e)

    ! --- 4. ASCII DOS plot (states per unit cell per unit energy, capped for the flat-band peak)
    print '(/, a)', '  E        DOS'
    do i = 1, n_e, 2
        e = e_grid(i)
        nbar = min(50, nint(25.0_dp * dos(i)))
        bar = repeat('#', nbar)
        print '(f6.2, 2x, a)', e, bar
    end do
end program kagome_bands
```

**The Hamiltonian.** Each site has four nearest neighbours; between any two sublattices there are two bonds, at ±δ, whose Bloch phases combine into 2cos(k·δ): that's why H(k) is real symmetric and Jacobi suffices. The three cosines correspond to the three bond directions a₁/2, a₂/2 and (a₂ − a₁)/2.

**The flat band.** With hopping −t, the top band sits at exactly E = +2t for every k; the program checks this to rounding error (about 10⁻¹⁵) along the whole path. Physically, it comes from **destructive interference**: a state localised on a hexagon, with alternating signs on its six sites, can't hop out, because the amplitudes reaching any outside site cancel. Such compact localised states exist at every position, forming a band with no dispersion, infinite effective mass and zero kinetic energy: interactions dominate, which is why kagome materials host unusual correlated phases.

**Dirac points.** At K the two lower bands touch at E = −t (the program prints |E₁ − E₂| ≈ 0): a Dirac point, as in graphene. At Γ the flat band touches the middle band quadratically. The bottom of the spectrum is at −4t (at Γ), so the bands span [−4t, 2t].

**Density of states.** The uniform 300 × 300 grid covers the Brillouin zone through the reciprocal lattice vectors b₁ and b₂ (defined by aᵢ·bⱼ = 2πδᵢⱼ), with points shifted by half a step to avoid sampling exactly at high-symmetry points. Each eigenvalue is spread into a Gaussian of width σ = 0.04t, and the DOS integrates to 3 (one state per band per unit cell; the printed value differs slightly from 3 because the integral is a sum over a coarse 0.1t energy grid, which samples the narrow flat-band spike crudely). Exactly a third of all eigenvalues are at 2t: in the ASCII plot the flat band is a tall spike at E = 2 (capped at 50 characters). The two dispersive bands show **van Hove peaks** (logarithmic singularities from saddle points at M) at E = −2t and E = 0, and the DOS dips to zero linearly at the Dirac energy E = −t.

**Extensions.** Add next-nearest-neighbour hopping t′ and watch the flat band acquire dispersion; add a spin–orbit term (complex Haldane-like hopping), which opens gaps at the Dirac points and makes the flat band topological (it needs complex Hermitian H(k): use `zheev` or write a Hermitian Jacobi); compute the Fermi surface at the van Hove filling; parallelise the k-point loop with OpenMP (Module 23), where every k-point is independent.
:::
