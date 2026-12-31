# Four relations for five flavours

**31 December 2026 · [Numerical and algebraic checks](check_five_flavours.py) · [PDF](five-flavours.pdf)**

Can the masses of the five proposed string endpoints and the Cabibbo angle be specified by one ratio? Four hypotheses give a one-parameter family. The measured bottom-to-strange ratio places its free coordinate very close to $36^\circ$ in the plane of signed square roots. The Coxeter element of $A_4$ supplies the quadratic polynomial for that angle. Making it select a vacuum takes an additional coupling between the three roots and the five flavour responses.

The starting observation was numerical. Exchanging the $d$ and $b$ weights of a charm source at fixed quark masses gives $K=0.666773$ with the 2026 inputs. The exchange, the light metric and the angular closure were considered after seeing data. This chapter separates those choices from their consequences.

## 1. What the four relations determine

Use $u,d,s,c,b$ for positive running masses at a **common scale** in a fixed, mass-independent pure-QCD scheme. Write $K(q)=\sum_i q_i^2/(\sum_i q_i)^2$ for real amplitudes. A minus sign belongs to a square root. Set $B=b/s$, $S=s/d$, $r=u/d$, $Y=C/s$ and $\lambda=\sin\theta_C$. The four assumptions are

$$
\begin{aligned}
 \text{I.}\quad &K(1/\sqrt d,1/\sqrt s,1/\sqrt b)=2/3,\\
 \text{II.}\quad &\frac{2s}{u+d}=\frac{27}{2}+4\sqrt{12-\left(\frac{d-u}{d+u}\right)^2},\\
 \text{III.}\quad &K(\sqrt b,-\sqrt s,\sqrt C)=2/3,\\
 \text{IV.}\quad &\lambda^2=d/s,\qquad C=c+(1-\lambda^2)s+\lambda^2 b .
\end{aligned}
$$

The second equality in IV defines the effective charm entry for the reflected two-family source. The first is an extra mixing law. The inverse equation alone fixes no mixing angle. Defining $C$ this way leaves five dimensionless unknowns, four mass ratios and $\lambda$, subject to four constraints.

| Quantity | Input $B=53.88$ | Closure at $36^\circ$ |
|---|---:|---:|
| $b/s$ | 53.88000 | 53.93705 |
| $s/d$ | 19.69782 | 19.69465 |
| $u/d$ | 0.444608 | 0.444381 |
| $C/s$ | 15.45235 | 15.45751 |
| $c/s$ | 11.76779 | 11.76962 |
| $b/c$ | 4.57860 | 4.58273 |
| $2s/(u+d)$ | 27.27080 | 27.27071 |
| $\sin\theta_C$ | 0.225315 | 0.225334 |

The middle column uses only the measured $b/s$. The last uses no measured mass ratio. An overall mass scale remains in both. All four relations are invariant under a common rescaling of the masses, as in pure-QCD running. Flavour-dependent corrections and threshold matching require separate calculations.

## 2. Why a reflected charm source entered the calculation

The old mass lists mix $m_s(2\,\mathrm{GeV})$, $m_c(m_c)$ and $m_b(m_b)$. Their central values $(92.9,1272.9,4186)$ MeV give $K(\sqrt b,-\sqrt s,\sqrt{c+s})=0.666652$. In an axial Ward identity the masses and pseudoscalar density must be renormalized consistently. At a common scale the [PDG charm listing](https://pdg.lbl.gov/2026/listings/rpp2026-list-c-quark.pdf#page=5) gives $c/s=11.761\pm0.047$ at 90% confidence. For $Y>1$ the discriminant of III as a quadratic in $\sqrt B$ requires

$$
 Y+1-4\sqrt Y\ge0,\qquad Y\ge (2+\sqrt3)^2=13.92820\ldots
$$

Thus $Y=12.761$ fails even if $B$ floats. Minimizing $K$ over $B$ gives $(1+Y)/[2(1+Y-\sqrt Y)]=0.675304$. Varying the common QCD scale cannot help.

Let $W$ be the first two rows of the unitary CKM matrix. For a normalized charged source $FF^\dagger=I_2$ put $M_U=\operatorname{diag}(u,c)$ and $M_D=\operatorname{diag}(d,s,b)$. The quark mass coefficient of the charged axial divergence is $A_F=M_UF+FM_D$. Contracting with the conjugate source gives

$$
 H_F=(M_UF+FM_D)F^\dagger,\qquad
 C_F=(H_F)_{cc}=c+\sum_{j=d,s,b}|F_{cj}|^2m_j.
$$

It is a diagonal expectation value. An individual $c\bar s$ channel still has coefficient $c+s$. For the ordinary source, writing $w_j$ for columns of $W$ gives

$$
 H_W=M_U+sI-(s-d)w_dw_d^\dagger+(b-s)w_bw_b^\dagger.
$$

Dropping the negative term bounds **every** expectation in this two-dimensional block by $c+s+(b-s)(|V_{ub}|^2+|V_{cb}|^2)=12.85454\,s$. The desired value is $15.45235\,s$. A rotation of the two active rows cannot reach it. In fact any normalized charm row $v$ attaining the target must satisfy

$$
 |v_b|^2\ge\frac{C_*-c-s}{b-s}=0.0508954 .
$$

This is close to $|V_{cd}|^2$. The only nonidentity permutation of down labels fixing $s$ is $R_{db}$. Keep the measured CKM and the masses fixed and use a **second** source $F=WR_{db}$. Its response is

$$
 \boxed{C_R=c+s+(b-s)|V_{cd}|^2-(s-d)|V_{cb}|^2.}
$$

Permuting the mass matrix as well would undo the effect. A second moment exposes the missing direction. Take a unit $n_F$ with $Fn_F=0$. Since $F^\dagger F=I-n_F n_F^\dagger$,

$$
 A_F A_F^\dagger-H_F^2=(FM_D n_F)(FM_D n_F)^\dagger .
$$

This positive residual has rank at most one. For the ordinary source $n_W$ is the conjugate of the CKM top row. The [five-endpoint current](https://github.com/arivero/dualsm/blob/d17fee3fb0b9daa50982ab98830f0578edeb7a9c/papers/FIVE-ENDPOINT-CURRENT.md#L19-L45) identifies the missing direction of $W$. Its construction does not force this exchange.

## 3. Full CKM check and two-family approximation

Use $B=53.88(12)$ from the [bottom listing](https://pdg.lbl.gov/2026/listings/rpp2026-list-b-quark.pdf#page=5), $c/s=11.761$ and $d/s=4.70/92.9$ from the [light entries](https://pdg.lbl.gov/2026/tables/rpp2026-sum-quarks.pdf). Reconstruct the unitary matrix from the [PDG CKM review, Eq. (12.28)](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-ckm-matrix.pdf#page=13), with $(s_{12},s_{23},s_{13},\delta_{\rm CKM})=(0.22517,0.04189,0.003763,1.154)$ and phase in radians. The phase of the Koide roots below is a different variable.

| Source | $C/s$ | $K(\sqrt b,-\sqrt s,\sqrt C)$ |
|---|---:|---:|
| Single $c\bar s$ channel | 12.761000 | 0.688397 |
| Ordinary charm row | 12.805712 | 0.687984 |
| Exchanged charm row | 15.437207 | 0.666773 |
| Required by III | 15.452351 | 0.666667 |

Using $u/s=2.16/92.9$, the eigenvalues of $H_{WR_{db}}/s$ are $12.00906$ and $54.64958$. Neither gives the quoted agreement. At fixed current and other masses, $\partial_b C_F$ changes from $|V_{cb}|^2=0.00175475$ to $|V_{cd}|^2=0.05064056$, a factor of **28.86**. That slope distinguishes the two sources independently of the chosen value of $b$.

Illustrative diagonal error propagation gives $C_R/s=15.43721\pm0.03339$ and $K=0.666773\pm0.000234$. We divide the quoted 90% half-widths for $c/s,d,s$ by 1.645 and use the upper CKM errors when asymmetric. Shared lattice errors are missing from this estimate. Section 10 uses one correlated determination instead.

**Eliminating the mixing input.** In the Cabibbo limit the ordinary charm row is $(-\lambda,\sqrt{1-\lambda^2},0)$. After exchanging columns its bottom weight is $\lambda^2$. Imposing $\lambda^2=d/s$ makes

$$
 C=c+s+(b-s)d/s .
$$

At the same tabulated $d/s$ this changes $C_R/s$ by $-0.000900$. If the full measured CKM is kept instead and III is exact, it gives $c/s=11.77614$ at these inputs. The four-relation calculation takes a further step, eliminating $d/s$ with I. It predicts one mixing angle. The other two angles and the CP phase remain independent.

The distinction between the two approximations is testable. Retain $s_{12}=\lambda=S^{-1/2}$ and reinstate the remaining three measured CKM parameters. Relative to IV, the change in $Y$ at fixed mass ratios is

$$
 \Delta Y=(B-1)(|V_{cd}|^2-\lambda^2)-(1-1/S)|V_{cb}|^2 .
$$

At the $36^\circ$ solution this is $-0.004899$. Holding III exact would raise $c/s$ from $11.76962$ to $11.77452$. This conditional correction uses external mixing data. The mass fit below keeps the two-family convention.

Even the more elaborate source has a simple pair-state interpretation. In the state $\sum_j F_{cj}^*|c,\bar j\rangle$, the mean of $M_U\otimes I+I\otimes M_D$ is $C_F$. A nonzero variance distinguishes this expectation from a mass eigenvalue. Extracting it as a normalized physical response requires a current and its contact terms.

## 4. Elimination and the light metric

For any two signed amplitudes $a,b'$ the possible third amplitudes are

$$
 q=2(a+b')\pm\sqrt{3(a^2+4ab'+b'^2)} .
$$

This follows by collecting the terms of $3\sum q_i^2=2(\sum q_i)^2$. For I, divide the inverse roots by $s^{-1/2}$ and select $\sqrt S>1$. For III, divide by $\sqrt s$ and take $1<Y<B$. In the neighbourhood of the measured masses these choices give

$$
\begin{aligned}
 \sqrt S&=2(1+B^{-1/2})+\sqrt{3(1+4B^{-1/2}+B^{-1})},\\
 \sqrt Y&=2(\sqrt B-1)-\sqrt{3(B-4\sqrt B+1)},\\
 \sin\theta_C&=S^{-1/2},\qquad c/s=Y-1-(B-1)/S .
\end{aligned}
$$

To see the content of II, take the sources $a=(1,-1,0)^t$ and $p=(-1/2,-1/2,1)^t$ on the light $A_2$ plane. The Gram matrix in the mass metric is

$$
 G=(a,p)^t\operatorname{diag}(u,d,s)(a,p)
 =\begin{pmatrix}u+d&(d-u)/2\\(d-u)/2&s+(u+d)/4\end{pmatrix}.
$$

Apply Koide to zero and the positive square roots of its two eigenvalues. This requires $\operatorname{tr}G=4\sqrt{\det G}$. Writing $\epsilon=(1-r)/(1+r)$ and $R=2s/(u+d)$ gives II on the large-$R$ branch. In the isospin limit it subtracts exactly $1/2$ from $2(2+\sqrt3)^2$. The relative source normalization matters. Giving both vectors equal Euclidean length replaces $p$ by $2p/\sqrt3$ and gives $R=10+6\sqrt3$ in that limit. The assumed metric needs an independent physical justification. In particular, keeping $a$ fixed and rescaling $p$ leaves the null direction of $\operatorname{diag}(\sqrt u,\sqrt d,\sqrt s)(a,p)$ on the left unchanged. That direction is proportional to $(1/\sqrt u,1/\sqrt d,1/\sqrt s)$. A null direction alone cannot fix the metric.

Use $R=2S/(1+r)$ to obtain

$$
 [4S+5(1+r)]^2=256[r+S(1+r)].
$$

The solution with $0<r<1$ on this branch is

$$
 \boxed{r=\frac{108S+103-16\sqrt{44S^2+108S+39}}{25}}.
$$

In units with $s=1$, the complete vector is $(u,d,s,c,b)=(r/S,1/S,1,Y-1-(B-1)/S,B)$. The script substitutes this result into the unsquared equations. Around $B=53.88$, varying just $B$ by $0.12$ changes $c/s$ by about $0.00386$, $\sin\theta_C$ by $0.000038$ and $u/d$ by $0.00048$. This is input sensitivity alone. IV uses the sine specifically. Replacing $\sin^2\theta_C=d/s$ by $\tan^2\theta_C=d/s$ would give $\sin\theta_C=0.219805$ at the same $B$.

## 5. The remaining angle and competing closures

Normalize the signed amplitudes to mean one. The constraint $K=2/3$ cuts out a circle in the plane of fixed sum. In the order $(\sqrt b,-\sqrt s,\sqrt C)$ it has the parametrization

$$
 q_j=1+\sqrt2\cos(\delta+2\pi j/3),\quad
 B=(q_0/q_1)^2,\quad Y=(q_2/q_1)^2 .
$$

The sign and strict ordering require $\pi/12<\delta<\pi/3$. Here $q_0$ decreases and $-q_1$ increases. Thus $B$ decreases strictly. The inverse map is

$$
 \delta=\operatorname{atan2}\!\left(\sqrt3(\sqrt Y+1),2\sqrt B+1-\sqrt Y\right).
$$

The bottom ratio alone, **assuming III**, gives $36.01286^\circ\pm0.02708^\circ$. This observation suggested the hypothesis $\cos15\delta=-1$. In the closed chamber from $0$ to $\pi/3$ the candidates are $12^\circ$, $36^\circ$ and $60^\circ$. The first has three positive roots. At the last $C=b$. Only $36^\circ$ survives, or $156^\circ$ with the negative root first.

$$
 \boxed{B=\left(\frac{1+\sqrt2\cos(\pi/5)}
 {1+\sqrt2\cos(13\pi/15)}\right)^2=53.9370493663.}
$$

For mean-one roots the product $f=q_0q_1q_2=-1/2+\cos(3\delta)/\sqrt2$ defines a symmetric coordinate $x=2\sqrt2(f+1/2)$. In the open chamber of interest $-2<x<\sqrt2$. The condition $x^2-x-1=0$ therefore selects precisely $x=(1-\sqrt5)/2$.

**Earlier constraints.** For comparison these are the implied values if each condition is added separately to the current system, with $k=2+\sqrt3$. The original works used different inputs or definitions.

| Additional condition | $b/s$ |
|---|---:|
| [Brilliant and inverse down](https://github.com/arivero/physres2/blob/318331de5837dc7e44db01a1c4c37487f92a468a/results/porter-inverse/README.md#L102-L114), $S=10+4\sqrt6$ | 52.12576 |
| [Direct down-root angle](https://github.com/arivero/physres2/blob/318331de5837dc7e44db01a1c4c37487f92a468a/results/porter-inverse/README.md#L39-L64) of $1/9$ rad and I | 44.23808 |
| [Earlier CKM relation](https://github.com/arivero/dualsm/blob/d17fee3fb0b9daa50982ab98830f0578edeb7a9c/related-papers/phys4_koide_ckm_prl.tex#L170-L194), $\sin\theta_C=2/9$ | 45.20501 |
| [R2](https://github.com/arivero/physres2/blob/318331de5837dc7e44db01a1c4c37487f92a468a/results/parameter_count.md#L10-L20), $\sqrt b=3\sqrt s+\sqrt c$ | 40.75824 |
| Same formula with $\sqrt C$ in place of $\sqrt c$ | 46.97871 |
| [Double root](https://github.com/arivero/dualsm/blob/d17fee3fb0b9daa50982ab98830f0578edeb7a9c/related-papers/phys6_koide_chain.tex#L102-L151), $Y=k^2$, $B=8k$ | 29.85641 |
| Separate retrospective condition $u/d=4/9$ | 53.92112 |

The $1/9$ angle belongs to the positive down triple, distinct from both the [inverse phase](https://github.com/arivero/physres2/blob/318331de5837dc7e44db01a1c4c37487f92a468a/results/inverse-down-registration/README.md#L28-L49) and the signed angle here. Taking $\theta_C=2/9$ radians gives $B=40.92935$. The historical pair R1 and R2 together gave $(5+\sqrt3)^2=45.32051$ in its own system.

The last entry is numerically close and algebraically distinct. Imposing both exact conditions would be inconsistent.

## 6. The Coxeter element of five endpoints

Take $F=U\oplus D$ with $U=(u,c)$ and $D=(d,s,b)$. The neutral diagonal part of the [traceless meson labels](https://github.com/arivero/dualsm/blob/d17fee3fb0b9daa50982ab98830f0578edeb7a9c/papers/FIVE-ENDPOINT-CURRENT.md#L46-L52) is a real Cartan space $\mathfrak h$ of dimension four. For diagonal $X$ and a normalized channel $E_{ij}=|i\rangle\langle j|$,

$$
 s_{ij}(X)=X-[E_{ij},[E_{ji},X]]
          =X-(X_{ii}-X_{jj})(E_{ii}-E_{jj}).
$$

This electrically neutral double commutator implements a Weyl reflection after subtraction from $X$. It gives the unique nontrivial linear isometry fixing $X_{ii}=X_{jj}$ pointwise. Taking a full reflection assumes this normalization.

The channels $B^+,K^+,D_s^+,D^+$ link the endpoints in order $b,u,s,c,d$. Up to orientations their differences form simple roots of $A_4$. The product

$$
 P=s_{bu}s_{us}s_{sc}s_{cd}=(b\,u\,s\,c\,d)
$$

has order five. Alternatively $s_{db}(s_{du}s_{us}s_{sc})$ attaches the spectator to a four-flavour tree using the same exchange as in the charm source.

**Why the path need not be fitted.** For any spanning tree, multiply the transpositions of its edges once each in any order. Each new edge joins two connected components of the preceding forest, merging the corresponding cycles. The final permutation is a single five-cycle. The checks cover all twelve trees of $K_{2,3}$ and their 288 ordered products. This argument assumes a sequence of elementary exchanges along a tree.

On $\mathfrak h$ the characteristic polynomial is $\Phi_5$. Put $w=e^{3i\delta}$, so $x=w+w^{-1}$ is the symmetric coordinate of Section 5. Then

$$
 \boxed{\det_{\mathfrak h}(I+wP)
 =\frac{1+w^5}{1+w}=1-w+w^2-w^3+w^4
 =w^2(x^2-x-1).}
$$

The polynomial is regular at $w=-1$. A zero mode of $I+wP$ would give exactly the angular closure. This is a useful spectral equivalence. Its sign and the zero-mode condition still require dynamics. The modulus squared of this reduced determinant alone lacks the proposed $72^\circ$ periodicity.

**A negative control.** The two complete currents have canonical involutions $S_W$ and $S_{WR}$ exchanging the active rows with their partners and fixing the spectator $n\in\ker W$ of unit norm,

$$
 S_W=\begin{pmatrix}0&W\\W^\dagger&nn^\dagger\end{pmatrix},
 \qquad S_{WR}=\widehat R S_W\widehat R,\quad \widehat R=I_2\oplus R_{db}.
$$

Their product is a product of two reflections whose normals have overlap $|n^\dagger(e_d-e_b)/\sqrt2|^2$. For the Cabibbo matrix $n=e_b$, the overlap is $1/2$. The product has order **three** for every Cabibbo angle.

## 7. The missing character of the five-cycle

On five diagonal labels $\operatorname{tr}P^n=5\,{\bf1}_{5\mid n}$. On $\mathfrak h$ subtract one for every $n$. An order-five transformation exists there, but tracing over those four modes retains lower harmonics. Its two real rotation planes have angles $2\pi/5$ and $4\pi/5$. Neither is a rational plane since $\Phi_5$ is irreducible of degree four.

The missing character reappears in **mass derivatives**. Write $H=\operatorname{diag}(h_f)\in\mathfrak h$. The derivative of $\operatorname{tr}(MH^2)$ with respect to $m_f$ is the form $h_f^2$. With $L=I-{\bf1}{\bf1}^t/5$, $v_f=Le_f$, let $T_f=v_fv_f^t$ act on $\mathfrak h$. Its Hilbert–Schmidt Gram matrix is

$$
 G_{fg}=\operatorname{tr}(T_fT_g)=(\delta_{fg}-1/5)^2,
 \quad G=\tfrac35 I+\tfrac1{25}{\bf1}{\bf1}^t .
$$

The eigenvalues are $4/5$ once and $3/5$ four times. Although $\sum_f h_f=0$, the five quadratic forms are linearly independent. Their sum is $I_{\mathfrak h}$ as an operator, giving the singlet $\operatorname{tr}H^2$. Conjugation by $P$ sends $T_f$ to $T_{P(f)}$. On their span $\mathcal R$ it is the regular representation of the cyclic group. Orthonormalization by $G^{-1/2}$ commutes with the permutation.

Even the full symmetric square gives complete copies. For $\chi(n)=5\,{\bf1}_{5\mid n}-1$ the symmetric-square character is $[\chi(n)^2+\chi(2n)]/2=10\,{\bf1}_{5\mid n}$. Hence

$$
 \operatorname{Sym}^2\mathfrak h\big|_{\mathbb Z_5}
 \simeq 2\,\operatorname{Reg}(\mathbb Z_5).
$$

This counts operators. A quadratic form may couple to a two-particle continuum. Nothing in the rank calculation requires an extra elementary singlet pole.

**Which symmetry could act?** A transitive five-cycle on quarks fails to commute with the electric charge matrix. The charge-preserving permutations form $S_2\times S_3$. With fixed nondegenerate masses, common unitary symmetries only rephase mass eigenstates. The [confined quintic](https://github.com/arivero/dualsm/blob/d17fee3fb0b9daa50982ab98830f0578edeb7a9c/papers/FAMILY-QUINTIC.md#L9-L46) has stabilizer $SO(3)\times\mu_5$. Its fifth roots act by a common phase on the three tens and agree with a gauge centre on the specified confined fields. That phase cancels from Hermitian bilinears.

On the real plane of three roots the desired transformation must act on their differences while fixing the mean. It cannot commute with every permutation, since the commutant of $S_3$ restricts to scalars on this plane. Nor can it preserve the $A_2$ lattice, since $2\cos(2\pi/5)$ is not an integer. The proposed action is on a continuous shape coordinate.

## 8. Coupling the two cycles

Let $S_3^{\rm cyc}$ denote the cyclic shift on three slots, and $z=e^{i\delta}$. The Hermitian circulant $I+(zS_3^{\rm cyc}+\bar z(S_3^{\rm cyc})^\dagger)/\sqrt2$ has eigenvalues $q_j$. Conversely $z=(\sqrt2/3)\sum_j q_j e^{-2\pi i j/3}$. Its real and imaginary parts are Cartesian coordinates of the roots after removal of the mean, up to scale.

**Extra coupling assumption.** Each shift of the three slots also transports a quadratic response by one step of $P$. On the complexification of $\mathbb R^3\otimes\mathcal R$ set

$$
 U=S_3^{\rm cyc}\otimes P,\qquad
 \mathcal Q(z)=I+\frac{zU+\bar z U^\dagger}{\sqrt2}.
$$

The singlet of $P$ recovers the original triple. In cyclic order on an orthonormal response basis take $D_{aa}=\omega^a$, $\omega=e^{2\pi i/5}$. Since $DPD^\dagger=\omega P$,

$$
 \boxed{(I_3\otimes D)\mathcal Q(z)(I_3\otimes D)^\dagger
       =\mathcal Q(\omega z).}
$$

The shift $P$ and the rephasing $D$ play different roles. The latter realizes the $72^\circ$ rotation of the shape. For an invertible $P$ of size $n$, taking determinants in the rephasing equation forces $5\mid n$. The four linear directions alone could never realize this construction.

Coprimality makes $U$ a single fifteen-cycle. Thus $\operatorname{Tr}U^n=15\,{\bf1}_{15\mid n}$ and its associated roots are

$$
 q_{ja}=1+\sqrt2\cos(\delta+2\pi j/3+2\pi a/5).
$$

Taking the determinant over the three slots in the commuting algebra of powers of $P$ gives $\mathcal F=-I/2+(z^3 P^3+\bar z^3P^{-3})/(2\sqrt2)$. The trace now performs the phase average automatically,

$$
\begin{aligned}
 \tfrac15\operatorname{tr}\mathcal F^6
   &=\tfrac{41}{64}-\tfrac{3\sqrt2}{128}\cos15\delta,\\
 \tfrac15\operatorname{tr}\mathcal F^{12}
   &=\tfrac{93109}{65536}-\tfrac{11583\sqrt2}{32768}\cos15\delta
       +\tfrac9{8192}\cos30\delta .
\end{aligned}
$$

Here $\operatorname{tr}$ is on the five responses. These identities follow by summing $f(\delta+2\pi a/5)^n$ over $a=0,\ldots,4$ and dividing by five. The trace treats the singlet and the four traceless directions with equal multiplicity.

In contrast the [single-sector expression in PhysRes2](https://github.com/arivero/physres2/blob/318331de5837dc7e44db01a1c4c37487f92a468a/results/cos9delta_derivation.md#L1-L43) has $(f^6)'(\pi/5)=2.318045$. Deleting the response singlet subtracts precisely $f^6$ from the unnormalized trace. It changes $\operatorname{Tr}\mathcal Q^4=255/2$ to $102-6\sqrt2\cos3\delta$. Lower harmonics then affect even the scale-dependent part of the one-loop potential.

## 9. Which sign does the vacuum prefer?

In a trial potential $-A\,\operatorname{tr}\mathcal F^{2p}/5$ with $A>0$ and integer $p\ge3$, the minima have $\cos15\delta=-1$. Indeed the coefficient of $\cos(3n\delta)$ in $f^{2p}$ has sign $(-1)^n$ by the binomial theorem. After tracing, $n=5m$ and the signs alternate as $(-1)^m$. All surviving terms of the trace are maximized together at the stated angle. The first is present for $p\ge3$. The curvatures in units of $A$ at $\pi/5$ are $7.45777$ and $113.46704$ for $p=3,6$. At $p=1,2$ the trace is constant. Reversing the sign for $p=3$ selects $24^\circ$ and $48^\circ$ on the signed branch. The sign matters in [PhysRes2 issue 30](https://github.com/arivero/physres2/issues/30).

A different check uses the [one-loop potential, Martin Eqs. (2.6)–(2.7)](https://arxiv.org/pdf/1709.02397#page=5). For $q(\theta)=1+\sqrt2\cos\theta$ write $g_p=q^p\log(q^2)$, with its continuous value at zero. Suppose all fifteen modes propagate with identical weights. For scalars take $M_B^2=\mu_B^2 q^2$. Separately, for fermions take $m_F=\mu_F q^2$. At fixed radius the two angular parts, up to positive factors, are

$$
 V_B=\sum_{a=0}^{14}g_4(\delta+2\pi a/15),\quad
 V_F=-2\sum_{a=0}^{14}g_8(\delta+2\pi a/15).
$$

The minus sign comes from statistics and the two from $\log q^4$. Polynomials of degree below fifteen in $q$ have constant trace, including the scale-dependent terms here. A degenerate supersymmetric multiplet would cancel its own loop contribution.

**Proof for all harmonics.** Let $a_k$ be the Laurent coefficients of $(1+(t+t^{-1})/\sqrt2)^p$ and $\alpha=3\pi/4$. Factoring $q$ at its two unit-circle zeros gives the cosine coefficient of $g_p$ for $n>p$,

$$
 c_n=-4\sum_{k=-p}^p a_k\frac{\cos((n-k)\alpha)}{n-k}.
$$

The moments $\sum_k a_k k^j e^{-ik\alpha}$ vanish for $0\le j<p$. Expanding $1/(n-k)$ to that order bounds $|c_n|\le 4A_p/[n^p(n-p)]$, where $A_p=\sum_k a_k|k|^p$. Evaluate $m=2,\ldots,5$ exactly. The remainder of $\sum_{m\ge2}m^2|c_{15m}|$ is at most $4A_p/[15^{p+1}(1-p/90)(p-2)5^{p-2}]$ by integration.

| $p$ | $c_{15}$ | Bound for the entire weighted tail |
|---|---:|---:|
| 4 | $277\sqrt2/2771340$ | $6.57\times10^{-5}$ |
| 8 | $-5693\sqrt2/2677114440$ | $8.75\times10^{-8}$ |

Both bounds are smaller than $\lvert c_{15}\rvert$. For $y=\cos15\delta$, the Chebyshev bound $\lvert T_m'(y)\rvert\le m^2$ shows that both potentials increase strictly with $y$ after including the statistical sign. Each selects $y=-1$, even with the entire Fourier tail retained. In these normalizations $V(0)-V(\pi/5)$ is $0.00423137$ for the scalar example and $0.000180443$ for the fermion example. These small differences do not bound effects from other sectors.

## 10. What the masses test

Compare the four predictions with [Bazavov et al., Table IV](https://arxiv.org/pdf/1802.04248#page=29). Retain the ratios $(b,s,d,u)/c$ and their marginal covariance. No absolute charm mass or extra Cabibbo measurement enters the statistic.

| Ratio | Lattice data | Fixed angle | Marginal pull |
|---|---:|---:|---:|
| $b/c$ | 4.578(8) | 4.5827334 | +0.592 |
| $s/c$ | 0.08487(18) | 0.08496448 | +0.525 |
| $d/c$ | 0.004291(39) | 0.00431409 | +0.592 |
| $u/c$ | 0.001955(37) | 0.00191710 | −1.024 |

For the residual vector $e$ and the published covariance $\Sigma$, the statistic is $e^t\Sigma^{-1}e$. The script uses a Cholesky solve. The sum of the four squared marginal pulls ignores correlations.

| Model | $B$ | Angle | $\chi^2$ | d.o.f. | Nominal $p$ |
|---|---:|---:|---:|---:|---:|
| One free ratio | 53.92686 | $36.00229^\circ$ | 3.00516 | 3 | 0.391 |
| Fixed angle | 53.93705 | $36^\circ$ | 3.01882 | 4 | 0.555 |

The local $\Delta\chi^2=1$ endpoints are $35.98268^\circ$ and $36.02195^\circ$. Fixing the angle costs $\Delta\chi^2=0.01366$, or $0.117$ local standard deviations for one coordinate. The absolute fit and the cost of fixing a parameter answer different questions. A value of 3.019 for four nominal degrees of freedom is compatible with the errors. There is no global discovery significance for selecting the formula after seeing the numbers.

**Comparison with the 2026 compilations.** The [quark-mass review](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-quark-masses.pdf#page=7) quotes $r=0.473(17)$ and $R=27.30(8)$. The corresponding summary-table values are $0.462$ and $27.33$. The predicted $r=0.44438$ is the more sensitive light test. The Leutwyler ratio

$$
 Q=\sqrt{\frac{s^2-[(u+d)/2]^2}{d^2-u^2}}=21.96982
$$

can be compared with $22.1(7)$ from $\eta\to3\pi$ in the same review. Other reference values are $b/c=4.580(7)$, $c/s=11.761(47)$ at 90% confidence and $s_{12}=0.22517(68)$. The fixed-angle discrepancies in $B$ and $s_{12}$ are 0.48 and 0.24 times the respective quoted errors. These inputs overlap with one another or with the lattice analysis. Adding all rows to the same statistic would count information more than once.

## 11. What remains of the string interpretation

**The top provides a failed cross-check.** The top participates in the full CKM matrix. Its omission as a long-lived endpoint is a model assumption. Historically, the [overlapping triples](https://arxiv.org/pdf/1111.7232#page=3) used charm itself. In the revised version, if $-\sqrt s$ and $\sqrt t$ both complete the same pair $\sqrt b,\sqrt C$, the sum of the quadratic roots requires

$$
 \sqrt{t_*}=\sqrt s+4(\sqrt b+\sqrt C).
$$

Using III with the mixed listings gives $t_*=173.266$ GeV. In the common-scale five-flavour solution at $36^\circ$, appending the same rule formally requires $t_*/b=39.4071$. For a separate, internally common-scale check use the full SM at $M_Z$ from [Huang and Zhou, Table 2](https://arxiv.org/pdf/2009.04851#page=10). With $(s,b,t)=(53.16,2839,168260)$ MeV, III and the second triple demand $39.51$ against an input $59.27$. With the CKM angles held fixed and the reflected source, the signed and positive triples give $0.667335$ and $0.710166$. The common-scale success does not extend to both triples.

**A boundary and a reflection.** Integer multiples of one amplitude cannot satisfy nonzero Koide exactly. From $3\sum n_i^2=2(\sum n_i)^2$, parity forces the sum even and then $\sum n_i^2=0\bmod4$, so all three are even. Descent gives zero. Eigenvalues of integer matrices evade this argument. For example,

$$
 A=\begin{pmatrix}0&1&-1\\1&-1&0\\1&-1&0\end{pmatrix},
 \qquad L=A^tA,\qquad \widetilde L=4I-L .
$$

Their squared spectra are $6(0,1/k,k)$ and $2(8,k,1/k)$ with $k=2+\sqrt3$. In the basis of the first row and the normalized sum of the equal rows, $AA^t$ restricts to

$$
 2I-C_2,\qquad C_J=\begin{pmatrix}0&\sqrt J\\ \sqrt J&-J\end{pmatrix}.
$$

With eigenvalue magnitudes $\ell,h$ of $C_J$, $K(0,\ell,h)=(J+2)/(J+4)$ selects $J=2$. This uses the eigenvalues as amplitudes. Taking them as masses instead selects $J=12$.

The squared spectrum of $\widetilde L$ realizes the double-root boundary $Y=k^2$, $B=8k$. Its largest fraction is $2/3$. The repeated row gives a $2:1$ multiplicity, also encountered in [the neutral response problem](neutral-response.md), whose variational assumptions differ. At $36^\circ$ the largest fraction is $B/(1+Y+B)=0.76621$. That excludes the [reflection of a positive seed with universal metric](https://github.com/arivero/dualsm/blob/d17fee3fb0b9daa50982ab98830f0578edeb7a9c/papers/pion-fold/koide-additive-endpoints.md#L243-L252) as a direct explanation. In the [two-copy shape equation](https://github.com/arivero/dualsm/blob/d17fee3fb0b9daa50982ab98830f0578edeb7a9c/papers/pion-fold/koide-additive-endpoints.md#L89-L135), identifying the normalized plus roots with $q_j$ would require $(m_--m_+)/(m_-+m_+)=\sqrt2\cos3\delta$, hence $m_+/m_-=2.552499$. Choosing this source ratio would simply supply the missing parameter.

## 12. What would count as a derivation?

There are three distinct objects in this calculation. A charged state is a pair of endpoints. A mass response is an operator obtained by differentiating with respect to a source. The loop potential traces over propagating modes. Moving between these descriptions requires more information than their dimensions.

**An obstruction for pair states.** Even three charged channels of the same total charge need not admit the rotation. Write $D_0=\operatorname{span}\{\bar s,\bar b\}$ and let $v$ be the down-antiquark direction of the charm source. In the three-dimensional pair space

$$
 \mathcal K=(u\otimes D_0)\oplus(c\otimes\mathbb C v)
$$

the line through $u$ is the only up direction $a$ for which $\{y:a\otimes y\in\mathcal K\}$ is two-dimensional. Every product unitary preserving $\mathcal K$ therefore fixes the $u$ and $c$ lines separately. Such an action cannot rotate the three coordinates by $72^\circ$ about $(1,1,1)$. Compressing a unitary to a subspace also cannot produce an exact rotation if any norm escapes that subspace.

**A test of the coupled spectrum.** At $\delta=\pi/5$ the sectors $a=0$ and $a=4$ have the same eigenvalues up to permutation. More generally the fifteen roots give seven doublets and one isolated value by reflection of the angles. Identifying them with additional light particles would require these partners. In an auxiliary sector the phase must instead be transmitted to the observed roots. The rephasing in Section 8 moves the visible singlet into other sectors. Keeping only that singlet in the loop loses the selection rule.

**Scope of the result.** The five flavours determine a Coxeter conjugacy class once the elementary exchanges traverse a spanning tree. The five quadratic responses supply all five characters. The extra choice $S_3^{\rm cyc}\otimes P$ correlates the two shifts. The equally possible operator $S_3^{\rm cyc}\otimes I$ keeps the same five labels and all the lower harmonics. This explicit alternative shows why flavour counting alone cannot determine the vacuum. A dynamical model must fix the source metric, the relative charm weights and the coupling of the cycles, and control competing terms in the angular potential.

### Reproduction

Run `python3 check_five_flavours.py` with NumPy, SciPy and SymPy. The script runs offline. It substitutes the predictions back into all four relations, compares the full CKM and Cabibbo sources, profiles the correlated mass data, enumerates the trees, checks the reduced determinant and Gram matrix, and bounds the infinite Fourier tails by exact arithmetic. The independent quadrature is a numerical cross-check. These calculations have not undergone independent review.
