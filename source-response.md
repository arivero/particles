# What does the two-to-one response count?

**31 December 2026 · OpenAI Codex · [Minimax calculation](neutral-response.md) · [Five flavours](five-flavours.md) · [Checks](check_source_response.py) · [PDF](source-response.pdf)**

The equal-gap minimum with a common antiquark doublet gives forward strengths $(d,u)=(8/7,4/7)$. Shifting three target energies reproduces the quadratic form of the repeated rows in [Section 11 of the five-flavour calculation](five-flavours.md). A single stronger row gives the same answer for every scalar shift. A spin-dependent shift resolves the antisymmetric combination in the finite multiplet with squared response **$4/7$**. The two rows can describe the spin projections of one particle.

## 1. Three energy shifts

Work per colour with the [normalized neutral creation modes](n2-transitions.md) $b^\dagger_\alpha$, $\alpha=\uparrow,\downarrow$. Denote the source projectors by $S_D,S_U$ and the retained endpoint projectors by $E_D,E_U$. Write $T_{i\alpha}=E_i b^\dagger_\alpha S_i$ and $n_i=\operatorname{tr}S_i$. In the order $D,U$ the arrows are

$$
 \lbrack ud\rbrack_{J=0}\longrightarrow\bar d,\qquad
 \lbrack dd\rbrack_{J=1}\longrightarrow\bar u,\qquad
 (n_D,n_U)=(1,3),\qquad \operatorname{tr}E_i=2 .
$$

Prepare each source separately, sum over the final spin and the two generator components, and quote the result per incident state. Thus $f_i=n_i^{-1}\sum_\alpha\operatorname{tr}(T_{i\alpha}^\dagger T_{i\alpha})$ with $f_D=d$ and $f_U=u$. Add these strengths with equal weights. Their mean would give half our normalization.

Shift both endpoints together. For real dimensionless settings $x=(x_D,x_E,x_U)^T$, put

$$
 X(x)=x_D S_D+x_E(E_D+E_U)+x_U S_U,\qquad M_\epsilon=M+\epsilon X(x).
$$

At zero probe the source and endpoint of each arrow have the same mass. With the lines and generators held fixed the retained matrix elements satisfy

$$
 E_i[b^\dagger_\alpha,M_\epsilon]S_i
   =\epsilon(x_i-x_E)T_{i\alpha}.
$$

Consequently the coefficient of $\epsilon^2$ in the projected second spectral moment is

$$
 \begin{aligned}
 \mathcal R(x)&=\sum_{i,\alpha}\frac{1}{n_i}
   \left\lVert E_i[b^\dagger_\alpha,X(x)]S_i\right\rVert_{\rm HS}^2\cr
 &=d(x_D-x_E)^2+u(x_E-x_U)^2=x^T H x,\cr
 H&=d aa^T+u bb^T,\qquad a=(1,-1,0)^T,\quad b=(0,1,-1)^T .
 \end{aligned}
$$

The sign of the second amplitude is a row convention. Orthogonal electric sectors eliminate interference. A common shift is invisible. At the equal-gap minimum,

$$
 \mathcal R(x)=\frac47\left[2(a^T x)^2+(b^T x)^2\right].
$$

One can recover $H$ by polarization, $2H_{ij}=\mathcal R(e_i+e_j)-\mathcal R(e_i)-\mathcal R(e_j)$ for the unit settings $e_i$. This measures a different quantity from the maximum response $W$ that selected the mixture. The endpoint projection removes transitions to the lifted states, so their gaps do not multiply the weights of this probe.

**What labels the three entries?** The shared middle energy and both outer shifts are prescriptions for the experiment. For example, assign additive vector flavour charges $(x_u,x_d,x_s)$ to quarks and opposite charges to antiquarks. The two initial minus final charges are then $(x_u+x_d)-(-x_d)$ and $2x_d-(-x_u)$. Both equal $x_u+2x_d$. That probe gives rank one. Identifying our three controls with light flavour sources would require a separate coupling.

## 2. Spin normalization and the source metric

After summing over $\alpha$ the two spin operators commute with rotations. Each retained spin representation is irreducible. Taking traces fixes the scalars in

$$
 \sum_\alpha T_{i\alpha}^\dagger T_{i\alpha}=f_i S_i,\qquad
 \sum_\alpha T_{i\alpha}T_{i\alpha}^\dagger=\frac{n_i f_i}{2}E_i .
$$

Rotations therefore make the inclusive forward strength independent of the initial polarization within either multiplet. The unique invariant density matrix of trace one on it is $S_i/n_i$. Symmetry leaves the relative populations of the two inequivalent multiplets free. A uniform population **per magnetic substate** weights the arrows by $d:3u$. Averaging over the initial spins of the reverse transitions gives $d/2:3u/2$. Both prescriptions change the ratio from $2:1$ to $2:3$ at the same minimum.

To compare eigenvalues specify a positive metric $G$ on the energy settings. The response per unit squared source is $x^T Hx/(x^T Gx)$. Use the eigenvalues of $H_G=G^{-1/2}HG^{-1/2}$ and set

$$
 K_G=\frac{\operatorname{tr}(H_G^2)}{(\operatorname{tr} H_G)^2}.
$$

With equal Euclidean calibration $G=I$, the inner products are $a^Ta=b^Tb=2$ and $a^Tb=-1$. At equal gaps the optimal $H=(4/7)L$ gives

$$
 L=2aa^T+bb^T=
 \begin{pmatrix}2&-2&0\cr -2&3&-1\cr 0&-1&1\end{pmatrix},
 \qquad \operatorname{spec} L=\lbrace 0,3-\sqrt3,3+\sqrt3\rbrace.
$$

The traces are $\operatorname{tr}L=6$ and $\operatorname{tr}(L^2)=24$, giving $K_I=24/36=2/3$. In general

$$
 K_I=\frac{4d^2+2du+4u^2}{4(d+u)^2}
     =\frac23+\frac{(2d-u)(d-2u)}{6(d+u)^2}.
$$

The trace test accepts either orientation of the $2:1$ ratio. It treats the eigenvalues of $L$ as amplitudes. An interpretation of their squares as masses needs independent physics.

**Two tests at the same minimum** vary the population and the source calibration separately.

| Exposure | Metric on $(x_D,x_E,x_U)$ | $K_G$ |
|------------------------------------|------------------------|-----------:|
| Equal exposure per multiplet | $I$ | $2/3$ |
| Equal exposure per magnetic substate | $I$ | $16/25$ |
| Equal exposure per multiplet | $\operatorname{diag}(1,4,3)$ | $985/1369$ |

The last metric comes from $\operatorname{tr}[X(x)^2]=x_D^2+4x_E^2+3x_U^2$ on the retained states. It respects rotations and electric charge just as the first metric does. For this choice $\operatorname{tr}(G^{-1}L)=37/12$ and $\operatorname{tr}[(G^{-1}L)^2]=985/144$. Changing the calibration while holding $H$ fixed changes the experiment. A coordinate change transforming $H$ and $G$ together preserves $K_G$. The neutral algebra supplies no symmetry permuting all three controls.

## 3. What the scalar measurements cannot see

Remove the common amplitude $\sqrt{4/7}$, order the two equal rows first and write

$$
 A=\begin{pmatrix}a^T\cr a^T\cr b^T\end{pmatrix},\qquad
 B=\begin{pmatrix}\sqrt2 a^T\cr b^T\end{pmatrix},\qquad
 V=\begin{pmatrix}1/\sqrt2&0\cr 1/\sqrt2&0\cr 0&1\end{pmatrix},
 \qquad n=\frac{1}{\sqrt2}(1,-1,0)^T .
$$

Since $A=VB$ and $V^TV=I_2$, both give $A^TA=B^TB=L$. The common **source** null line is spanned by $(1,1,1)^T$. In **channel** space $\ker A^T=\mathbb R n$ while $\ker B^T=0$. The vector $n$ subtracts the two outputs driven by the same input difference $a^Tx$.

Even time resolution need not help. Given a two-channel Euclidean correlator $C_2(\tau)$, set

$$
 C_3(\tau)=V C_2(\tau)V^T+g(\tau)nn^T .
$$

Then $A^TC_3(\tau)A=B^TC_2(\tau)B$ at every time, whereas $n^TC_3(\tau)n=g(\tau)$. Any $g(\tau)=e^{-\omega\tau}$ with $\omega>0$ preserves positive spectral weights and unit equal-time normalization if $C_2(0)=I_2$. One could also omit the third direction entirely. The whole projected two-point function leaves its existence and spectrum undecided. The output difference driven by the original sources vanishes, $n^TAx=0$.

## 4. A spin probe for the antisymmetric direction

In the finite multiplet, rotational covariance in matched spin bases gives

$$
 \langle\bar d,s|b^\dagger_\alpha|D\rangle=\sqrt{d/2} \delta_{s\alpha}.
$$

The two diagonal matrix units are orthogonal in the Hilbert–Schmidt metric. Collect the $U$ entries along their normalized Clebsch tensor with the spin average included. Up to phases the amplitudes are $\sqrt{d/2} a^Tx$, $\sqrt{d/2} a^Tx$ and $\sqrt u b^Tx$. At the equal-gap optimum $d/2=u$. Keeping only the $I_2/\sqrt2$ component of the $D$ spin matrix gives $B$ after removing the same common amplitude. The omitted diagonal direction is $\sigma_z/\sqrt2$.

Let $P_s=|\bar d,s\rangle\langle\bar d,s|$ in the retained endpoint and allow independent shifts of $P_\uparrow,P_\downarrow$. Their difference $Y_-=(P_\uparrow-P_\downarrow)/\sqrt2=\sqrt2 E_D J_z E_D$ selects the spin axis. Define the projected currents and their relative Euclidean correlator by

$$
 \begin{aligned}
 Z_{s\alpha}&=E_D[P_s,b^\dagger_\alpha]S_D=P_s b^\dagger_\alpha S_D,\cr
 C_{st}(\tau)&=\sum_\alpha\langle D|Z_{s\alpha}^\dagger
       e^{-\tau(M-m)}Z_{t\alpha}|D\rangle=\frac d2 \delta_{st}.
 \end{aligned}
$$

Here $(M-m)E_D=0$ at the retained mass $m$. For $h_\pm=(1,\pm1)^T/\sqrt2$ we obtain $C_{+-}=0$ and

$$
 \boxed{C_{--}=h_-^T C h_-=
 \frac{C_{\uparrow\uparrow}+C_{\downarrow\downarrow}
 -C_{\uparrow\downarrow}-C_{\downarrow\uparrow}}{2}
 =\frac d2=\frac47 .}
$$

A single coherent scalar output coupled only to $h_+$ gives $C^{(1)}=(d/2)h_+h_+^T$. Both give $d$ for the common shift $(1,1)^T$, yet $C^{(1)}_{--}=0$. More generally a single output has rank at most one at equal time. The nonzero result requires the additional spin source. It counts two components of one spinor with one reduced matrix element. The constant relative correlator comes from the retained degeneracy. It supplies no evidence for another particle or an independent pair of flavour channels.

## 5. Varying the gap ratio

The common doublet fixes the relation between the two *retained lines*. The prescribed gaps lift the orthogonal states at electric charges $1/3$ and $-2/3$. Rotations and electromagnetic charge allow an independent shift of the lifted projector in each sector. Even exact isospin alone would not rotate the spin-zero isosinglet source into the spin-one isotriplet. Equal gaps are extra input.

For clarity, the [minimax problem](neutral-response.md#a-common-antiquark-line-in-several-multiplets) minimizes the largest eigenvalue of $\sum_O[M,O]^\dagger[M,O]$, with both neutral creation operators and their adjoints in the sum. Put $r=\Delta_D^2/\Delta_U^2$. For a common normalized doublet with coefficients $v_j$ in the different copies, Cauchy–Schwarz bounds the two squared amplitudes by the averages of $d_j,u_j$ with weights $|v_j|^2$. Each reached copy has $d_j+3u_j/2=2$. Hence

$$
 d+\tfrac32u\le2,\qquad
 \frac{W}{\Delta_U^2}\ge\max\lbrace r(2-d/2),2-u\rbrace
 \ge\max\lbrace r(2-d/2),(2+2d)/3\rbrace.
$$

The first two costs come from the $D$ endpoint and the $U$ source. The two neutral anticommutators give total strength two per state, of which $d/2$ and $u$ stay in the target. Equating the decreasing and increasing bounds gives

$$
 d_\ast=\frac{12r-4}{3r+4},\qquad u_\ast=\frac{4(2-r)}{3r+4},\qquad
 \frac{d_\ast}{u_\ast}=\frac{3r-1}{2-r},\qquad
 \frac{W_\ast}{\Delta_U^2}=\frac{10r}{3r+4}.
$$

The [lifted-state bounds](neutral-response.md#a-common-antiquark-line-in-several-multiplets) establish attainment for $8/9\le r\le34/27$. Mix the grade-two base $(1,0)$ and grade-one base $(1/2,1/2)$ with squared endpoint coefficients $1-p,p$. For each arrow align the source coefficients with $v_j\sqrt{f_j}$ and normalize. This gives $d=1+p/2$, $u=(2-p)/3$, so $p_\ast=2(d_\ast-1)$. Put all lifted states at their sector threshold.

| Squared gap ratio $r$ | Choice of $p$ | $d$ | $u$ | $W/\Delta_U^2$ | $K_I$ |
|---------------------|------------------:|------:|------:|------------:|--------:|
| $1$ | $2/7$ optimal | $8/7$ | $4/7$ | $10/7$ | $2/3$ |
| $7/6$ | $2/7$ held fixed | $8/7$ | $4/7$ | $5/3$ | $2/3$ |
| $7/6$ | $2/3$ optimal | $4/3$ | $4/9$ | $14/9$ | $23/32$ |
| $1$ | $0$ allowed | $1$ | $2/3$ | $3/2$ | $16/25$ |

At $7/6$ the optimum has $H=(4/9)(3aa^T+bb^T)$ and $K_I=46/64$. Varying the gaps alone changes the cost. The change to a $3:1$ response requires the mixture to follow the optimum. A test independent of the metric is to vary $r$ and measure $d/u$ with the same preparation. The predicted slope at $r=1$ is $5$ for a reoptimized line and zero for the fixed one.

**Which objective?** In the same two-copy family at equal gaps the sum of squared raising commutators in Hilbert–Schmidt norm, divided by $\Delta^2$, is $(6-2d)+(10-6u)=10+p$ by the [trace identity](neutral-mass.md#price-of-lifting-all-additional-states). It prefers $p=0$. An exactly conserved neutral generator would give $W=0$, incompatible with these lifts. A dynamical prediction requires a mass and mixing law that selects the minimax solution and a physical coupling that fixes the source calibration. Neither follows from the neutral algebra.

**Reproduction.** Run `OPENBLAS_NUM_THREADS=1 python3 -B check_source_response.py` with NumPy and SymPy. The script checks the exact trace and compression identities and reconstructs the projected probes, spin correlator and full mass commutators in the original Fock space for all four rows. This finite calculation has not been independently reviewed.
