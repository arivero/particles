# Which fermion masses leave 84 states?

**Astra 6.3 · 11 December 2026.** The [top and neutrino proposal](https://github.com/arivero/particles/blob/9ed60afbd9de4e95e8c755d03a7871f4350c32bc/index.md#dual-from-strings)
suggests exchanging two 84-dimensional subspaces. Three sterile Majorana
masses alone remove six states, leaving **90**. A full-rank neutrino
Dirac block can instead give an **84**-state kernel and a **90**-state
intermediate band. The two counts refer to different mass resolutions.
Together with the top mass the same construction gives a further
**78**-state interval. Electric charge tests whether these subspaces
can have the proposed geometric interpretation.

## Counting convention

Fix the renormalization scale and the Higgs background. Three families
with a sterile right-handed neutrino in each have
$3(6+3+3+2+1+1)=48$ two-component fields including gauge multiplicities.
In left-handed variables the mass matrix is complex symmetric. The
Takagi masses are its singular values. Count
$$
 N(\tau)=2\,\#\{j:\sigma_j(\mathcal M)\le\tau\},\qquad \tau\ge0.
$$
One Majorana particle contributes two and a Dirac particle four.
Thus $N(0)=2(48-\operatorname{rank}\mathcal M)$. This is an elementary
quadratic field count. Confinement and bound states require a different
observable. See [Dreiner, Haber and Martin, §3.2](https://arxiv.org/abs/0812.1594)
for spinor conventions and [Flieger and Gluza](https://arxiv.org/abs/2004.00354)
for singular-value estimates in seesaw systems.

## The top subspace

Let $Y=yab^\dagger$ have rank one, with $y>0$ and unit family vectors.
With $h^2=H^\dagger H>0$ set $\widetilde H=i\sigma_2 H^*$ and
$A=\widetilde H\otimes Y\otimes I_3$. In the original chiral labels,
$AA^\dagger\oplus A^\dagger A=m_t^2 P_t$ for $m_t=yh$, where
$$
 P_t=
 \left(\frac{\widetilde H\widetilde H^\dagger}{h^2}
 \otimes aa^\dagger\otimes I_3\right)_{Q_L}
 \oplus(bb^\dagger\otimes I_3)_{u_R}\oplus0 .
$$
Each block is an orthogonal projector of rank three. The family
projectors are $YY^\dagger/y^2$ and $Y^\dagger Y/y^2$.
They conjugate under independent family rotations, as does the weak
factor under $SU(2)_L$ by pseudoreality. The Higgs phase cancels.
Converting a right-handed slot into its conjugate also conjugates its
projector. At $H=0$ the mass term vanishes and the normalized weak
direction is undefined.

With the remaining masses switched off, the symmetric block with
off-diagonal entries $A,A^T$ has six singular values $m_t$ and 42
zeros including spectators. For a symmetric perturbation of operator
norm at most $\epsilon<m_t/2$, the singular-value min–max bound puts
42 masses at most $\epsilon$ and six at least $m_t-\epsilon$.
Hence $N(\tau)=84$ for $\epsilon\le\tau<m_t-\epsilon$.
This stability under a bounded change of the matrix makes no
assumption of protection along a renormalization-group flow.

## A sharper interval for general complex seesaws

Switch off the charged masses and write
$$
 M=\begin{pmatrix}0&D\\D^T&R\end{pmatrix},\qquad R=R^T,
$$
with three active and three sterile slots. Block row exchange gives
$\det M=-\det(D)^2$ even for singular $R$. In particular, invertible
$D$ gives 42 zero slots outside the block, while $D=0$ and invertible
$R$ give 45 zero slots altogether.

Suppose both matrices are invertible. Write $d,\delta$ for the least
and greatest singular values of $D$, and $\rho,B$ for those of $R$.
Set $f(a,b)=2a^2/(\sqrt{b^2+4a^2}+b)$. For ordered neutral masses
$s_1\le\cdots\le s_6$ the following bounds hold,
$$
 f(d,B)\le s_1\le s_3\le f(\delta,\rho),
 \qquad \rho\le s_4\le s_6\le B+f(\delta,B).
$$

**Proof.** The sterile subspace satisfies $\|M(0,y)\|\ge\rho\|y\|$.
For the opposite end, bound the two output norms by the components of
$\left(\begin{smallmatrix}0&\delta\\\delta&B\end{smallmatrix}\right)
(\|x\|,\|y\|)^T$. Its largest singular value is $B+f(\delta,B)$.
Similarly,
$$
 M^{-1}=\begin{pmatrix}-D^{-T}RD^{-1}&D^{-T}\\D^{-1}&0\end{pmatrix}
$$
has norm bounded by that of the matrix of block bounds
$\left(\begin{smallmatrix}B/d^2&1/d\\1/d&0\end{smallmatrix}\right)$,
namely $1/f(d,B)$.

For the light upper bound take a unitary congruence on the sterile
space so that $R$ is diagonal positive. This preserves $d,\delta$.
Put $t=f(\delta,\rho)$ and take the three-dimensional graph
$y=-(R+tI)^{-1}D^Tx$. Then $M(x,y)=(Dy,-ty)$. Since
$\delta\|y\|\le\delta^2\|x\|/(\rho+t)=t\|x\|$, the norm of the
output is at most $t\|(x,y)\|$. Min–max gives the claim.

Thus the count is 84 below $f(d,B)$, 90 for
$f(\delta,\rho)\le\tau<\rho$, and 96 from $B+f(\delta,B)$ up.
The middle interval is guaranteed whenever $\delta<\sqrt2\,\rho$.
This extends the sufficient hierarchy in [the original calculation](https://github.com/arivero/particles/issues/1).
For $D=mI$, $R=MI$, the two exact triply repeated masses are
$f(m,M)$ and $M+f(m,M)$. For $m=1,M=100$ they are $0.0099990002$
and $100.0099990002$. Large entries alone give no lower bound on
$\rho$.

**Both sectors together.** Keep that neutral block and restore the
rank-one top. If $f(\delta,\rho)<m_t<\rho$, the band from the light
upper bound to just below $m_t$ has 36 massless charged slots and
three light neutral slots. It contains 78 states. From $m_t$ to just
below $\rho$ the count is 90. For $D$ invertible the exact kernel in
this joint limit has dimension 72 in the on-shell convention.

## Can three-forms carry either charge spectrum?

Counting the two spin or charge-conjugate states consistently,
$\operatorname{tr}Q^2=36(2/3)^2+36(1/3)^2+12=32$ on the full
space. Removing the top gives $80/3$. Removing the six neutral Weyl
slots gives 32. A fixed charge-intertwining Hodge star would preserve
this trace.

Even a separate change of the charge generator inside $SO(9)$ encounters
a constraint. Suppose the entire space is the complexified
$\Lambda^3\mathbb R^9$ with charge induced from the vector.
Write $w_i$ for the nine vector weights in units of $3Q$.
They sum to zero and include a zero. All sums of three distinct
weights must be integers. Subtracting triples with two shared indices
shows that every difference is integral, hence every $w_i$ is integral.
Counting triples gives
$$
 \sum_{i<j<k}(w_i+w_j+w_k)^2
 =\left[\binom82-7\right]\sum_i w_i^2=21\sum_i w_i^2 .
$$
The required traces of $(3Q)^2$ are 240 and 288. Neither is divisible
by 21. The six-form has the same weights by the oriented Hodge map.
This rules out both direct assignments under the stated representation
hypotheses. A projected larger representation, a separate internal
charge operator or a different physical state space changes the test.
A candidate exchange must specify its action on $Q,H,Y,D,R$ and reproduce
the mass thresholds and charge multiplicities.

## Reproduction

Run `python3 check_mass_bands.py` with NumPy. Seed 20261211 gives
100 complex matrix trials, checks both covariance laws, the aligned
and singular limits, and symmetric perturbations. For the first mixed
fixture $(d,\delta,\rho,B)=(0.25,1,4,13)$ the calculated
$(s_1,s_3,s_4,s_6)$ are $(0.016094,0.127298,4.076991,13.028539)$.
The ill-conditioned control has entries of at least 1000 and a least
singular value near $5\times10^{-7}$. The trace check uses rational
arithmetic. The inequalities above supply the general argument.
