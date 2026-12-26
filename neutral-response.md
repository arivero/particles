# How much breaking must one state see?

**26 December 2026 · [Particles #3](https://github.com/arivero/particles/issues/3) · [Mass blocks](neutral-mass.md) · [Checks](check_response.py) · [PDF](neutral-response.pdf)**

Lift every extra diquark-sector state by at least $\Delta$, keeping the two target arrows and their adjoints. For the largest squared response to breaking, the best of the four individual embeddings costs $3\Delta^2/2$. Allowing coherent mixtures with one common antiquark isodoublet lowers the optimum to **$10\Delta^2/7$**. At that optimum the normalized strengths must have ratio **$2:1$**. This prediction is conditional on the choice of quantity minimized. No vacuum principle selecting that minimum is assumed.

## What the response measures

Use the [rest-frame conventions](n2-transitions.md#1-conventions) before additional CPT completion. In each electric sector keep a source spin multiplet $S$ and its reached spin doublet $E$ at one mass $m>0$. Write the same letters for their orthogonal projectors, $T=S+E$, $U=1-T$. Keep $M$ Hermitian and invariant under rotations and electric charge, with $M=m$ on $T$ and $M\ge m+\Delta$ on $U$. The targets are the scalar $D=[ud]$ and vector $U_{\rm src}=[dd]$ with their respective antiquarks. The meson sources below are scalars.

Let $O$ range over both neutral raising operators $b^\dagger_\alpha$ and their adjoints, with the normalization fixed once for the whole space. Define
$$
 W(M)=\left\|\sum_O [M,O]^\dagger[M,O]\right\|_{\rm op}.
$$
For a unit mass eigenstate $i$ the expectation inside the norm is the second spectral moment
$$
 \sum_{O,j}(m_j-m_i)^2|\langle j|O|i\rangle|^2
$$
by inserting a complete mass basis. This is the finite-dimensional use of a [strength sum rule](https://inspirehep.net/literature/132684). The norm also allows coherent initial states. At the two-level minima below a mass eigenstate attains it. The [earlier cost](neutral-mass.md#price-of-lifting-all-additional-states) sums the raising contribution over a basis. It equals half the trace of the positive operator above.

The strengths $(f,g)$ are the spin-averaged forward and reverse squared matrix elements summed over polarizations, so $g=f\,\mathrm{rank}(S)/2$. The grade assignments permit only $S\to E$ within the target under raising. In an exact multiplet the physical squared strengths are $2m$ times these numbers. After breaking, the calculation measures the failure of these fixed normalized operators to commute with mass. It makes no assumption that a new conserved supercharge exists.

## Exact cost for a fixed pair

Set $\Phi(P)=\sum_O O^\dagger P O$. Define
$$
 L=T\Phi(U)T=(2-f)S+(2-g)E,\qquad K=U\Phi(T)U.
$$
The first identity uses the two canonical anticommutators and rotational invariance. Then
$$
 \boxed{\quad\min_M W(M)=\Delta^2\max(\|L\|_{\rm op},\|K\|_{\rm op}) .\quad}
$$
Indeed on $T$ the response is at least $\Delta^2 L$. On $U$ its compression dominates $B K B$ for $B=M|_U-mI$. Testing on $B^{-1}v/\|B^{-1}v\|$ for a top eigenvector $v$ of $K$ proves the other bound. This holds for arbitrary mixing of repeated representations in the lifted space. Taking $M=mI+\Delta U$ gives precisely the block diagonal response $\Delta^2(L+K)$.

For the listed sources $\Phi(S)$ and $\Phi(E)$ act on opposite fermion parities. The columns $h_s,h_e$ give the norms of their compressions to $U$. The cost $c$ is the maximum of $2-f,2-g,h_s,h_e$.

| Base and grade | Arrow | $f$ | $g$ | $h_s$ | $h_e$ | $c$ |
|---|---|---:|---:|---:|---:|---:|
| Mesons | $M^-$ | 2 | 1 | 0 | 2 | 2 |
| Mesons | $M^0$ | 1 | 1/2 | 1/2 | 1 | 3/2 |
| $(0,1),2$ | D | 1 | 1/2 | 1/2 | 4/3 | 3/2 |
| | U | 2/3 | 1 | 3/2 | 4/3 | 3/2 |
| $(1,0),2$ | D | 1 | 1/2 | 1/2 | 1 | 3/2 |
| | U | 2/3 | 1 | 1 | 2/3 | 4/3 |
| $(1/2,1/2),1$ | D | 3/2 | 3/4 | 1/4 | 4/3 | 4/3 |
| | U | 1/3 | 1/2 | 1 | 2/3 | 5/3 |
| $(1/2,1/2),3$ | D | 1/2 | 1/4 | 3/4 | 1 | 7/4 |
| | U | 1 | 3/2 | 3/2 | 1 | 3/2 |

For an exact calculation, restrict to charge $q$ and form the source and full destination projectors by grade and the two Casimirs. For each required eigenvalue $\lambda$ multiply $(C-\mu I)/(\lambda-\mu)$ over the other eigenvalues $\mu$ of the Casimir. For the resulting full destination projector $P$, the reached projector is $E=2P\Phi(S)P/\mathrm{tr}(P\Phi(S)P)$. This retains the actual line in a repeated doublet. The [script](check_response.py) diagonalizes the two compressed matrices in a rational basis. For example, for the first U row, $U\Phi(S)U$ has positive eigenvalues $1/2,3/2$, each twice. The largest initial response is on a lifted spinor. Looking only at the retained pair would give $4/3$.

For gaps $\Delta_D,\Delta_U$ take the larger of the two costs $c_D\Delta_D^2,c_U\Delta_U^2$ in each embedding and minimize over rows. Base $(1,0)$ wins or ties for $r=\Delta_D^2/\Delta_U^2\le10/9$, the grade-one base for $r\ge10/9$. The other two cannot improve this bound. At equal gaps the first two diquark bases tie at $3\Delta^2/2$. In contrast the earlier raising-only trace cost for both arrows at equal gaps is smallest at grade three, with coefficient $5+4=9$ per colour. Thus the optimizer depends on the physical question.

## A common antiquark line in several multiplets

Allow a direct sum of the four embeddings, with arbitrary multiplicities. Keep one normalized antiquark doublet in the original spin and isospin channels, using the same coefficients $v_i$ for both charges in isospin-related bases. Keep the two original source types, each with its own normalized copy coefficients. These choices allow mixing of different original grades at the same $R$ and charge. Only the *lines* need to be isospin partners. The mass may break isospin. In each grade-one copy choose the reached line and the orthogonal line with zero direct strength, as in the [repeated-doublet calculation](neutral-mass.md#why-one-doublet-can-cost-two).

Write $d,u$ for the two forward strengths and $d_i,u_i$ for their single-copy values. Spin covariance fixes one Clebsch map per arrow since a spin doublet occurs once in the product of the source spin with spin one half. Rephase the two sources separately. The reduced D amplitude is $\sum_i v_i^*\sqrt{d_i}\,s_i$ for unit source coefficients $s$. Thus
$$
 d\le\sum_i |v_i|^2 d_i,\qquad
 u\le\sum_i |v_i|^2 u_i,\qquad
 \boxed{d+\tfrac32u\le2}.
$$
Every reached line in the table has $d_i+3u_i/2=2$. The orthogonal lines contribute zero. A rotation within repeated copies cannot beat the inequality.

The D endpoint and U source give
$$
 W_{\rm diquark}/\Delta_U^2
 \ \ge\ \max\{r(2-d/2),\,2-u\}
 \ \ge\ \max\{r(2-d/2),\,(2+2d)/3\}.
$$
At the crossing, the minimum possible value and required strengths are
$$
 C_*=\frac{10r}{3r+4},\qquad
 d_*=\frac{12r-4}{3r+4},\qquad u_*=\frac{4-2d_*}{3}.
$$
For $8/9\le r\le34/27$ this lower bound is attained. The interval is sufficient. No claim about its maximality is needed.

**Construction.** Combine base $(1,0)$ and the grade-one base, with squared doublet coefficients $1-p,p$ for $p=2(d_*-1)$. Choose the source coefficients $s_i=v_i\sqrt{f_i/f}$ separately for each arrow, where $f=\sum_i |v_i|^2f_i$. This saturates both amplitude bounds. Take the two-level mass in each charge sector. Its retained responses have maximum $C_*\Delta_U^2$. The following check of the lifted states is essential.

For either input multiplet $Z=S,E$ form the horizontal matrix of columns $(U O Z)_O$ using orthonormal input spin bases. Its squared norm is $h_z$. Resolve its output into the original lifted blocks and the combinations of original targets orthogonal to the newly retained ones. In the first part orthogonality bounds the squared norm by the average of $h_{z,i}$ with the squared input coefficients. For input $E$ the second part vanishes, since the adjoint lands along the selected source within the original target space. Thus
$$
 h_{e,D}\le 1+p/3,\qquad h_{e,U}\le 2/3.
$$
For input $S$ the second part has coefficient vector $v_i(f_i-f)/\sqrt f$ in the endpoint copies. The horizontal Clebsch matrix at unit forward strength has squared norm $\mathrm{rank}(S)/2$, by its reverse strength. The extra squared cost is therefore at most
$$
 \frac{\mathrm{rank}(S)}{2f}\,p(1-p)(f_1-f_2)^2.
$$
This gives $h_{s,D}\le1/2+1/32$ and $h_{s,U}\le1+1/8$. Throughout the stated interval $0\le p\le6/7$, so $1+p/3\le2-d_*/2$ and $1+1/8\le2-u_*$. Neither lifted block increases the optimum.

## An independent isospin test

Let the D and U endpoints have different unit coefficient vectors $v,w$ in isospin-related bases. The absolute isospin-raising overlap is $\eta=|v^\dagger w|$. Let $A$ be diagonal with entries $d_i$ on reached lines and one on the orthogonal lines. Cauchy–Schwarz gives $d\le v^\dagger A v$ and $3u/2\le w^\dagger(2I-A)w$. Since $\|A-I\|\le1/2$ and the difference of the two line projectors has eigenvalues $\pm\sqrt{1-\eta^2}$ on their span for distinct lines,
$$
 d+\tfrac32u \le 2+\sqrt{1-\eta^2},\qquad
 \frac{W_{\rm diquark}}{\Delta^2}\ge\frac{10-2\sqrt{1-\eta^2}}7
 \quad(\Delta_D=\Delta_U=\Delta).
$$
The second bound uses the two retained responses. A cost of $4\Delta^2/3$ or less requires $\eta^2\le8/9$, even if the free mixing angles are unknown. This gives another matrix element to test. No sharpness is claimed away from $\eta=1$.

## Checks and scope

* Equal gaps give $p=2/7$, $(d,u)=(8/7,4/7)$ and $C_*=10/7$. Keeping that doublet fixed while varying the sources cannot improve the maximum.
* Vary only the prescribed squared gap ratio to $7/6$ and reoptimize. The predicted doublet weight is $2/3$, the strengths are $4/3,4/9$ and the cost is $14\Delta_U^2/9$. The ratio changes to $3:1$. Direct mass commutators reproduce both cases and both interval endpoints. These are internal checks of the variational law.
* Drop the common isospin line. At equal gaps take $p_D=2/3$ and $p_U=0$. The cost drops to $4\Delta^2/3$ and $\eta^2=1/3$. This is an explicit test of the common-doublet premise.

For all four arrows take the maximum of the diquark result, $2\Delta_-^2$ and $3\Delta_0^2/2$ for the two mesons. Colour copies repeat the same operator norm. At equal gaps the charged meson fixes the full maximum. A measurement distinguishing the diquark optima would have to resolve that sector. Imposing any original pair of strengths keeps its own row as the single-embedding test. The mixed optimum is a separate prediction when the strengths are allowed to follow from the common line.

Run `OPENBLAS_NUM_THREADS=1 python3 check_response.py` with SymPy and NumPy. The first calculation uses exact Casimir projectors. The second builds the mixtures in the original orthonormal Fock basis, tests isospin raising, and diagonalizes the full response. The construction is kinematical. A [stationary vacuum and Ward identity](https://github.com/arivero/dualsm/issues/17) and [independent pole residues](https://github.com/arivero/physres2/issues/14) remain necessary for a particle interpretation.
