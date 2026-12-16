# A universal quartic-degree cutoff for explicit scalar CP violation

## Statement

Write $B_{ab}=H_a^\dagger H_b$ for $N\ge2$ doublets of equal hypercharge and
use summed indices in

$$V=Y_{ab}B_{ab}+\tfrac12 Z_{ab,cd}B_{ab}B_{cd},\qquad
Y_{ab}=\overline{Y_{ba}},\quad Z_{ab,cd}=Z_{cd,ab}=\overline{Z_{ba,dc}}.$$

Assume only that the eigenvalues of $Y$ are distinct; they need not be
positive or nonzero. Work with real-valued polynomials on this real
coefficient space, invariant under unitary changes of doublet basis and odd
under simultaneous complex conjugation. Count each $Z$ or $\bar Z$ once,
taking the largest such degree among terms. Polynomial $Y$ degree is free.
Let $D(N)$ be the least degree through which simultaneous vanishing of all
these tests implies a generalized CP symmetry of the potential.

Let $W$ consist of the distinct nonzero vectors $e_i+e_j-e_k-e_l$ up to
sign, with repetitions of indices allowed. A circuit is a minimally dependent
row set $C\subseteq W$. Its integer relation $c_C$ with relatively prime
entries is unique up to sign. The theorem is

$$D(N)=\max_{C\subseteq W\text{ circuit}}\|c_C\|_1.$$

At $N=2$ the circuit is $W$ itself. The result gives the sharp order of growth and exact values through $N = 5$:

$$D(2)=3,\quad D(3)=9,\quad D(4)=23,\quad D(5)=57,$$

$$\frac{(3N+1)2^N-(-1)^N}{9}\le D(N)\le N2^{N-1}\quad(N\ge3).$$

## From CP to integral relations

Diagonalize $Y$. The unitary part $X$ of any generalized CP transformation
satisfies $X\bar Y=YX$, so $(y_j-y_i)X_{ij}=0$. Thus $X$ is diagonal and
$X\bar X=I$: this is a CP symmetry of order two. Rephasing by half the
diagonal phases removes $X$. Conversely a real basis admits ordinary CP.
The stabilizer of the fixed ordered diagonal matrix is the diagonal torus,
whose central phase acts trivially. Permutations relabel masses and tensor
slots together; they do not stabilize that ordered matrix.

Use unordered bilinear products modulo conjugation, with one complex
coefficient per non-self-conjugate pair. There are no further quadratic
identities in $B$: complexifying the fields makes the two arrays independent,
so their matrix product ranges over all matrices of rank at most two.
A quadratic form zero there polarizes to zero on every pair of rank-one
matrices, since their sum has rank at most two. Matrix units span.

Count undaggered labels positively. Zero weight means matching multisets,
hence two diagonal factors or a reversed pair, with real coefficient.
Every weight in $W$ occurs by pairing positive and negative slots. Orient
each charged product by conjugation so equal weights have the same sign.
An overall reversal of the phase convention merely negates the rephasing.

Discard zero coefficients. Put the remaining weights in the rows of $A$,
including repeats, and let $\phi_a=\arg z_a$ modulo $\pi$. Reality requires
$A\alpha=-\phi$ modulo $\pi$. Smith reduction uses invertible integer
changes of coordinates on these circles. Nonzero diagonal multipliers are
surjective; the zero rows impose precisely $c^T\phi=0$ modulo $\pi$ for
all $c\in\ker_{\mathbb Z} A^T$. Equivalently, all the following vanish:

$$I_c=\operatorname{Im}\prod_a z_a^{c_a^+}\bar z_a^{c_a^-},
\qquad c_a^\pm=\max(\pm c_a,0).$$

Conjugates avoid negative powers. The moduli of a point and its conjugate
already agree; only these phases need testing.

### Why circuits suffice

Integral generation by primitive circuits is an existing result of
Bogart–Jensen–Thomas (math/0508628, Def. 1.1, Prop. 1.3 and the discussion
immediately following it). Here is a direct argument for this application.

Let the columns of $K$ be a lattice basis of the kernel, of rank $h>0$
(otherwise there are no constraints). Its quotient in the ambient integer
lattice is isomorphic to an image in a free lattice, hence free. Thus $K$
retains rank $h$ modulo every prime $p$. Select $h$ rows forming a block $T$
invertible modulo $p$. In $K\operatorname{adj}(T)$ the selected block is
$\det(T)I$. Each column lies on a circuit line: imposing its other $h-1$
selected zeros leaves just one rational dimension, ruling out smaller
support. Dividing each column by its content preserves independence modulo
$p$. The circuit span therefore has full rank and index divisible by no
prime. This is lattice generation, not generation of a polynomial ideal.

Two equal rows yield a degree-two difference and cannot occur together in
a larger circuit. Otherwise use every choice of coefficient for each weight.
Removing rows preserves exactly the circuits supported on the remaining
rows; tests touching a zero vanish. Since a root and its double already
give degree three, repeats never raise the maximum.

## Lifting detection without increasing quartic degree

A balanced monomial of degree $d$ pairs each outgoing slot with an incoming
slot of the same label. Use Hermiticity to express conjugates by reversed
slots. Insert the rank-one mass projector of that label on each of the $2d$
edges, allowing self-pairings. For instance, in the mass basis,

$$Z_{ab,cd} (P_i)_{ba} (P_i)_{dc}=Z_{ii,ii}$$

with $i$ fixed. In general the contraction selects the desired product up
to nonzero real normalization. At the point in question,

$$P_i=\prod_{j\ne i}\frac{Y-y_j I}{y_i-y_j}$$

is a real linear combination of $I,Y,\ldots,Y^{N-1}$. Expand multilinearly.
If the selected product has nonzero imaginary part, at least one contraction
with powers of $Y$ has nonzero imaginary part. Each such contraction closes
all unitary indices, and conjugation commutes with the real index sums.
Its imaginary part is a globally defined odd invariant polynomial of
$Z$ degree $d$ and $Y$ degree at most $2d(N-1)$.

All wirings and power choices give a finite spectrum-independent family.
The interpolation coefficients are used only pointwise: a labelled product
need not descend to a single polynomial on all spectra. No eigenvalue
denominators enter the tests. This proves sufficiency; at a CP-symmetric
point oddness and basis invariance force every test to vanish.

## Why no smaller cutoff works

Keep one charged coefficient per row of a circuit with primitive relation
$c$, and arbitrary real neutral terms. Take unit magnitudes, one phase
$\pi/(2c_a)$ and all others zero. Then $I_c=1$. At fixed diagonal $Y$,
torus averaging any invariant termwise leaves only balanced monomials.
For charged exponents $p,q$ of $z,\bar z$ this means $p-q=kc$ with integer
$k$, so the charged degree is

$$|k|\|c\|_1+2\sum_a\min(p_a,q_a).$$

Below $\|c\|_1$ only modulus squares and neutral variables remain. Values
at the point and its conjugate agree even for sums, so every odd polynomial
vanishes. Mass insertions do not change this. A large positive multiple of
$(\sum_i B_{ii})^2$ makes the quartic strictly positive away from zero by
compactness on the unit sphere, without changing charged support. Maximizing
over circuits proves the formula.

More precisely, on the **polynomial coordinate slice before localization**
(unchosen charged coordinates zero, chosen ones allowed to vanish), the
residual torus ring has free neutral variables and generators
$u_a=|z_a|^2$, $x+iy=\prod_a z_a^{c_a^+}\bar z_a^{c_a^-}$ with sole relation

$$x^2+y^2=\prod_a u_a^{|c_a|}.$$

Indeed, cancel matched pairs. What remains is a power of the complex
generator or its conjugate. After reducing mixed powers by the relation,
the remaining monomials have distinct exponent pairs, proving independence.
This is not the full unitary invariant ring or a statement about rational tests.

## Bounds and an explicit family

A rank-$r$ circuit has $r+1$ rows. Keep $r$ independent columns, preserving
the left kernel. Alternating maximal minors divided by their absolute gcd
give the primitive relation. Each row splits into two directed incidence
rows. Multilinearity yields at most $2^r$ determinants of magnitude at most
one: expand inductively on a row with at most one nonzero entry, or use the
constant null vector if every row retains both endpoints. Thus the degree
is at most $(r+1)2^r\le N2^{N-1}$. Equality in the last universal bound
would require full rank, all absolute cofactors equal to $2^{N-1}$ and gcd
one, impossible for $N\ge2$.

For $N\ge3$ use labels modulo $N$. Take $B_{10}^2$ and
$B_{i+1,i}B_{i+2,i}$ for $1\le i<N$, giving

$$w_0=2e_0-2e_1,\qquad w_i=2e_i-e_{i+1}-e_{i+2}.$$

Delete row and column 1 and order the remainder $2,3,\ldots,N-1,0$.
The matrix is upper triangular with diagonal 2. Its determinant is
$2^{N-1}$, so the relation space is one-dimensional. Set

$$c_0=\frac{2^N-(-1)^N}{3},\qquad
c_i=\frac{2^N+(-1)^{i-1}2^{N-i}}{3}\quad(1\le i<N).$$

These are positive integers since $2\equiv-1\pmod3$. Substitution gives
$2c_2=c_1$, $2c_j=c_{j-1}+c_{j-2}$ for $3\le j<N$, and
$2c_0=c_{N-1}+c_{N-2}$. Balance at 1 follows from zero row sums.
Full support proves minimality; odd $c_0$ and $c_1=2^{N-1}$ prove primitivity.
Using $\sum_{i=1}^{N-1}(-1)^{i-1}2^{N-i}=(2^N+2(-1)^N)/3$ gives

$$\|c\|_1=\frac{(3N+1)2^N-(-1)^N}{9}.$$

The coefficients $(\mathrm{i},1,\ldots,1)$ detect at precisely this degree
because $c_0$ is odd. Together the bounds give $D(N)=\Theta(N2^N)$,
without asserting optimal leading constants or equality to this family beyond five.

## Finite maxima and independent witness check

`certify_pc0893.py` generates weights by differencing two size-two multisets.
Sorted row entries modulo sign classify single-row orbits under permutations.
Any full-rank circuit can be moved to contain a chosen representative of
one orbit: permute all labels, then restore row orientations independently.
Both operations preserve absolute primitive degree. The program completes
each anchor in every possible way, allowing overlap. Deleting the last
coordinate is injective on zero-sum rows. All-zero cofactors score zero;
otherwise the unique relation gives a circuit on its nonzero support.

| $N$ | Weights | Anchored visits | Smaller-rank ceiling | Maximum |
|---:|---:|---:|---:|---:|
| 2 | 2 | 2 | 1 | 3 |
| 3 | 9 | 84 | 4 | 9 |
| 4 | 27 | 10,400 | 12 | 23 |
| 5 | 65 | 2,541,504 | 32 | 57 |

The ceiling $(N-1)2^{N-2}$ excludes every smaller rank. For these sizes
even the absolute Leibniz sum is at most $4!\,2^4=384$; cofactor sums
are at most 80 and balance components at most 160. Signed 64-bit arithmetic
therefore suffices. SymPy checks winning ranks and relations and separately
checks the family through 32 using exact integers.

The direct check takes no kernel vector as input. It rebuilds charges from
bilinears, splits signed exponents into two blocks, joins opposite charges
within the degree budget, then inserts every multiset of matched pairs.
This is exhaustive and unique since the signed difference and componentwise
minimum recover both exponents. For the stated coefficients the imaginary
part depends only on the first difference modulo four. The counts in the
[README](README.md) include the constant but omit free real spectators.
At each threshold exactly two monomials occur, with opposite imaginary
parts of magnitude one.

## Prior work

Identifiers below refer to arXiv. This comparison is nonexhaustive and
does not establish priority.

- **Separation and circuits.** Derksen–Kemper, *Computational Invariant Theory*,
  distinguishes separating from generating invariants. Domokos (2202.07002,
  Thm. 1.3 & Rem. 1.4) gives the characteristic-zero supportwise integer-span
  criterion for diagonalizable actions; Bürgisser et al. (2102.07727, §8)
  treat compact torus orbit equality. Bogart–Jensen–Thomas (math/0508628,
  Def. 1.1 & Prop. 1.3 and following paragraph) record integral circuit
  generation. These are foundations, not new lattice or separation claims.
- **Scalar CP tests.** Branco–Lavoura–Silva, *CP Violation* (Oxford, 1999),
  Davidson–Haber (hep-ph/0504050) and Gunion–Haber (hep-ph/0506227) provide
  CP and two-doublet basis criteria. Branco–Rebelo–Silva-Marcos (hep-ph/0502118)
  analyze diagonal-mass phase combinations; de Medeiros Varzielas–King–Luhn–Neder
  (1603.06942, App. B) catalog CP-odd contractions. Plantey–Solberg
  (2404.02004, §§2–3) give general criteria for a CP symmetry of order two
  without our simple-spectrum restriction. Here the question is optimal
  uniform degree, not existence of a CP test.
- **Symmetries and integer rows.** Ivanov (hep-ph/0609018, 1004.1802)
  develops potential geometry and symmetries. Ivanov–Keus–Vdovin (1112.1660,
  Thm. 3) bound finite rephasing groups by determinants. Ivanov–Nishi
  (1309.3682, §2) use Smith reduction; Branco–Ivanov (1511.02764) analyze
  dependent phase equations and CP. Our extremum uses a gcd-normalized
  sum of minors rather than the magnitude of one determinant.
- **Rings and gradings.** Trautner (1812.02614), Bento–Boto–Silva–Trautner
  (2009.01264) and Boto–Fernandes–Haber–Romão–Silva (2001.01430) treat
  two-doublet invariants, symmetries and the complex model. Belas–Silva
  (2510.02465) study flavour invariants; Bryan–Rajaraman (2604.18895v2)
  study the three-doublet Hilbert series and invariant constructions.
  Bonnefoy–Gendy–Grojean–Ruderman (2112.03889) address linear sensitivity
  in effective field theory. Counting invariants or changing the spurions
  does not determine which odd tests survive on every sparse scalar texture.
