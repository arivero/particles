# How much does electric charge mix the geometric 84?

**26 December 2026 · [Particles #4](https://github.com/arivero/particles/issues/4) · [Mass bands](mass-bands.md) · [Exact checks](check_charge_mixing.py) · [PDF](charge-mixing.pdf)**

The geometric 84 sits inside a 128-dimensional spinor. The same spinor admits the charges of four families including conjugates. Even the best relative orientation leaves a squared commutator of **33** between the geometric projector and $3Q$, with the ordinary Hilbert–Schmidt norm. A separate global family symmetry can protect an 84-state kernel in this space. It predicts three equal Dirac neutrino masses and forbids a rank-one top term in the symmetry limit.

## Two decompositions of the same space

Take the spin embedding $\mathrm{Spin}(9)\to\mathrm{Spin}(16)$, in which the real vector $V$ of dimension 16 restricts to the spinor of the nine-dimensional transverse rotation group. Choose the half-spin module $S$ of dimension 128 that restricts as
$$
 S=A\oplus B,\qquad A=\mathrm{Sym}^2_0\mathbb R^9,\qquad
 B=\Lambda^3\mathbb R^9,\qquad (\dim A,\dim B)=(44,84).
$$
This is the familiar bosonic branching in [Sati, §2](https://arxiv.org/abs/0909.4737). The three-form and its six-form Hodge dual describe the same polarizations, as in the [duality-symmetric formulation](https://arxiv.org/abs/hep-th/9711055). Hodge duality intertwines transverse rotations and preserves the projector $P$ onto $B$ under this identification.

Use the *internal* split $V=\mathbb R^{10}\oplus\mathbb R^6$ for comparison. Complexifying and choosing chiralities gives
$$
 S_{\mathbb C}=(16,4)\oplus(\overline{16},\overline4)
 \quad\text{under}\quad \mathrm{Spin}(10)\times\mathrm{Spin}(6).
$$
Indeed even exterior degree on $\mathbb C^5\oplus\mathbb C^3$ pairs even with even and odd with odd. The even degrees on $\mathbb C^5$ give $1+10+\bar5$ of $SU(5)$. Take $X=3Q$ with fundamental weights $(-1,-1,-1,3,0)$ there, and zero on $\mathbb C^3$. Thus the eight rotation frequencies in $V$, up to signs and ordering, are
$$
 x=(3,1,1,1,0,0,0,0),\qquad \mathrm{tr}_V X^2=24.
$$
On one family including conjugates the multiplicities at $0,\pm1,\pm2,\pm3$ are $4,6,6,2$, counting each sign separately. This is a comparison of representations. No generator mixing helicities is assumed to act as an internal symmetry of a four-dimensional chiral theory.

**The charge spectrum alone fixes the orbit.** Allow any generator in $\mathfrak{spin}(16)$ carrying four copies of these charges on $S$. Write $p_j=\sum_i x_i^j$ for its unknown rotation frequencies. Its half-spin weights are half of signed sums with one sign parity. Any seven signs are independent under the uniform measure. The mean square and fourth moment give
$$
 p_2/4=3,\qquad (3p_2^2-2p_4)/16=33/2,
 \qquad p_2=12,\quad p_4=84.
$$
Flipping two signs shows that every $x_i\pm x_j$ for distinct indices is integral. Either all frequencies are integers or all are half-odd integers. The largest squared frequency is at least $p_4/p_2=7$ and at most 12. This excludes half-odd integers and forces a frequency of magnitude three. The remaining squared sum of three gives exactly three unit frequencies. The Weyl group permutes axes and reverses evenly many signs, with a zero available to compensate any single sign flip.

## A sharp mixing bound

Use Hermitian generators and the inner product $\mathrm{tr}_V XY$. Write $\rho$ for their action on $S$. For every generator with the four-family spectrum above,
$$
 \boxed{\quad \|[P,\rho(X)]\|_{\rm HS}^2\ \ge\ 33 .\quad}
$$
Equality occurs. The estimate applies to a whole family of proposed identifications, including ones where the electric generator can mix the 44 and 84 before symmetry breaking.

**Step 1.** Split the Lie algebra orthogonally into $\mathfrak h=\mathfrak{spin}(9)$ and its complement $\mathfrak m$. The skew operators on the real 16 are the Clifford products of two and three distinct symmetric gamma matrices. They are trace-orthogonal, transform as two- and three-forms and have dimensions $36+84=120$. Hence $\mathfrak m$ is irreducible. Its generators have zero $A$-to-$A$ block. Such a block would give an invariant tensor with $3+2+2=7$ vector indices. Each component has some index of odd multiplicity and another absent index. Reversing those two axes rules it out.

The form $\|\rho(Y)|_A\|_{\rm HS}^2$ is constant on unit generators in each summand by irreducibility. On $\mathfrak h$ that constant is $11/2$. In fact, for a traceless generator with nine vector weights $w_i$, the symmetric-square trace is $11\sum w_i^2$ by summing $(w_i+w_j)^2$ over $i\le j$. Trace removal costs zero. The spinor 16 has twice the nine-vector trace of the square, by its half-sign weights. On the full algebra $\mathrm{tr}_S \rho(Y)^2=16\,\mathrm{tr}_V Y^2$, again by half-sign weights. The quadratic Casimir on $S$ for an orthonormal basis is therefore $120\cdot16/128=15$. Summing over the 44 input columns gives the constant on $\mathfrak m$,
$$
 \frac{44\cdot15-36\cdot11/2}{84}=\frac{11}{2}.
$$
This contribution goes entirely into $B$. The reverse block has the same norm, so
$$
 \|[P,\rho(Y)]\|_{\rm HS}^2=11\|Y_{\mathfrak m}\|_V^2 .
$$
In particular the entire infinitesimal stabilizer of the geometric splitting inside $\mathfrak{spin}(16)$ is $\mathfrak h$.

**Step 2.** In rotation coordinates the Cartan of $\mathfrak h$ is the column space of the $8\times4$ matrix $H$ with rows $(1,\pm1,\pm1,\pm1)/2$. Here $H^TH=2I$. The closest distance from the orbit of $X$ to $\mathfrak h$ can be computed in that Cartan up to signed permutations of $x$. To see this, conjugate a nearest element of $\mathfrak h$ into its Cartan. For that fixed element the closest orbit point maximizes the trace pairing. Differentiating along conjugations shows it commutes with the fixed element. The two can be put in a common rotation basis by the centralizer of the fixed element. All sign choices on the four nonzero entries are possible because of the zeros.

For a signed permutation $z$ of $x$, the squared projected length in ordinary eight-coordinate units is $\|H^Tz\|^2/2$. The eight rows are unit vectors forming two orthonormal bases, grouped by the parity of the number of minus signs. Cross inner products have magnitude $1/2$. If $k$ of the three unit coefficients lie opposite the coefficient of magnitude three, then
$$
 \|H^Tz\|^2\le12+3k+k(3-k)\le21 .
$$
Take all three opposite and choose their signs for positive cross terms. Restoring the factor two from the real rotation planes gives the minimum squared distance $2(12-21/2)=3$. This proves the bound.

**Consequence for masses.** On the on-shell labels use a self-adjoint mass or mass-squared operator. A charged Dirac pair has the same mass for both signs of charge. An isolated spectral band of a charge-preserving operator must commute with charge. For any such projector $P'$ on $S$, the largest charge difference in units of $3Q$ is six. Entry by entry in a charge basis this implies
$$
 \|P'-P\|_{\rm HS}^2\ge 33/36=11/12.
$$
A small deformation of the geometric projector has a finite distance to cover. For the unperturbed two-level mass operator $m_A(1-P)+m_BP$, the squared commutator is at least $33(m_A-m_B)^2$. Hodge exchange within $B$ cannot remove it.

## What survives with an independent family symmetry?

Even if the geometric projector is abandoned, the ordinary family action inherited from $\mathrm{Spin}(16)$ has a restriction. In the vector 16 the Standard Model acts on the realifications of the coloured three and the weak two of the fundamental five, plus six real singlets. The first two blocks are inequivalent complex types with nonzero hypercharge. Their orthogonal commutants are phases, so the centralizer in $SO(16)$ is $U(1)^2\times SO(6)$. Lifting adds at most a common spinor sign.

Let the phases on the colour and weak directions be $a,b$. In additive notation each even-degree spinor weight has a common offset $-(3a+2b)/2$. Before this offset the weights of $Q_L,u^c,L,N^c$ are $a+b,2a,3a+b,0$. Hence $Q_Lu^c$ and $LN^c$ have identical phase and identical family tensor $4\otimes4$. Both use the same Higgs doublet. Any subgroup of this centralizer admits exactly the same family tensors for these two Yukawas in a Standard Model effective theory. It cannot by itself forbid one while permitting the other. Further tensor restrictions from a unified interaction would be extra input.

Consider the following alternative with only the Standard Model gauged. Keep one family a singlet and let the other three transform under a single **global** $SU(3)_F$. Require the family action to respect the $SU(5)$ labels $T=10$, $F=\bar5$, $N=1$ and be irreducible of dimension three on each set of copies. It is then a triplet or antitriplet on each. Fix $T$ to be a triplet by overall conjugation. A single family-singlet Higgs acquires a neutral expectation value. Assume an invariant vacuum under $SU(3)_F$ and generic nonzero allowed Yukawas, including masses for all members of the fourth, singlet family.

There is a singlet in $3\otimes\bar3$ and none in $3\otimes3$. No singlet family mixes with a triplet. In left-handed notation the up, down, charged-lepton and neutral terms pair $TT$, $TF$, $FT$ and $FN$, respectively. Each allowed three-family quark block lifts 36 states and each lepton block lifts twelve. The four choices exhaust the possible orientations under these assumptions.

| $F$ | $N$ | Allowed Yukawas among the three families | Massless on-shell states |
|---|---|---|---:|
| $3$ | $3$ | None | 96 |
| $3$ | $\bar3$ | Neutrino | **84** |
| $\bar3$ | $\bar3$ | Down quark and charged lepton | 48 |
| $\bar3$ | $3$ | Down quark, charged lepton and neutrino | 36 |

Keeping the common triplet action on every gauge-charged field leaves two choices. Requiring at least one mass among the three families then forces the conjugate sterile triplet. This furnishes the second row. Schur's lemma fixes $D=yhI_3$ in paired orthonormal bases, with $h$ the Higgs expectation value in the [mass-band convention](mass-bands.md). Both Majorana blocks vanish. The three equal nonzero Dirac masses remove twelve states. The remaining multiplicities per sign at $1,2,3$ are $18,18,6$ with no neutral states. The alternative top limit would give $18,12,6$ and twelve neutral states. A rank-one up term is forbidden in every row.

These selection rules survive family-invariant perturbations, including kinetic renormalization and operators with more Higgs fields, while the allowed masses stay nonzero. The fourth family accounts for all 32 extra states. Its charged masses require electroweak breaking, and no viable heavy-family decoupling is shown. With the convention that a triplet contributes one, the cubic family anomaly of the second row is $10+5-1=14$. Gauging this symmetry would need additional matter or another anomaly-cancellation mechanism. A single family current has vanishing triangle with two Standard Model generators by tracelessness.

The family assignment supplies a conditional protection law and an independent degeneracy test. Its sterile conjugation is an added internal choice. The geometric duality does not select it. A physical realization still needs a reason for that choice, a viable treatment of the extra states and a breaking mechanism that lifts the degeneracy.

Run `python3 check_charge_mixing.py` to check the branching characters, the sharp Cartan distance, the two charge spectra and the four family assignments by exact arithmetic.
