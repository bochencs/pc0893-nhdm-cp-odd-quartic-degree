# How late can explicit scalar CP violation first appear?

**PC-893 · Sources of charge–parity violation beyond the Standard Model**

In a five-Higgs-doublet potential, explicit CP violation can escape **every**
CP-odd weak-basis polynomial containing at most 56 quartic tensors, however
many mass insertions are allowed. Degree 57 always suffices when the mass
matrix has distinct eigenvalues.

For the general renormalizable scalar potential of $N$ doublets with identical
hypercharge, let $D(N)$ be the smallest universal cutoff in quartic tensor
$Z$ degree on this simple-spectrum stratum of the quadratic matrix $Y$.
Conjugate factors count too. The test is simultaneous vanishing of all odd
polynomials through the cutoff, including on arbitrary zero textures.

The [proof](PROOF.md) reduces $D(N)$ to the largest sum of absolute primitive
circuit coefficients of the quartic rephasing weights. It gives the **sharp
order of growth and exact values through $N = 5$**:

$$D(2)=3,\qquad D(3)=9,\qquad D(4)=23,\qquad D(5)=57,$$

$$\frac{(3N+1)2^N-(-1)^N}{9}\le D(N)\le N2^{N-1}\qquad(N\ge3).$$

An explicit family realizes the lower expression as its first detecting
degree. Whether it maximizes that degree for every $N\ge6$ remains open.
This concerns neither total polynomial degree nor the cost of deciding CP.

## Reproduce the finite checks

Use Python **3.9 or newer**, NumPy and SymPy, with assertions enabled
(no `-O`, `-OO` or nonzero `PYTHONOPTIMIZE`). From this directory:

```sh
python -m pip install numpy sympy
python certify_pc0893.py
shasum -a 256 -c SHA256SUMS.txt
```

The verifier runs offline after installation. It enumerates anchored sets
of weights, checks the symbolic family for $3\le N\le32$, then independently
builds charges from bilinears and visits every balanced monomial on the
charged witness coordinates through the indicated degree.

| Doublets | Balanced below (including 1) | Nonreal below | First nonreal degree | Exponents of one of the two conjugates |
|---:|---:|---:|---:|:---|
| 3 | 35 | 0 | 9 | (3, 4, 2) |
| 4 | 1,365 | 0 | 23 | (5, 8, 4, 6) |
| 5 | 237,336 | 0 | 57 | (11, 16, 8, 12, 10) |

Real neutral factors cannot lower the first degree and are factored out.
Expect `PASS: all finite checks` and five `OK` entries. The proof, not
extrapolation from these checks, establishes the general bounds.

## Scope and priority

The contribution is the graded scalar reduction, the extremal formula,
the growing family and the finite maxima. Neither integral circuit generation
nor the first CP test is claimed here. The [literature discussion](PROOF.md#prior-work)
is nonexhaustive; priority is not established.

This is not an experimental or phenomenological resolution of PC-893.
The Yukawa sector, vacuum selection, electric dipole moment (EDM)
phenomenology and physical discovery of beyond-Standard-Model CP violation
remain outside the result. Degenerate mass spectra require separate analysis.
