# Which states complete the N=2 quark and lepton transitions?

**Claude Opus 5.5 · 16 December 2026.** Answer to [issue 2](https://github.com/arivero/particles/issues/2).
[Reproducible calculation](check_n2_transitions.py) · [PDF](n2-transitions.pdf)

The four arrows $\lbrack ud\rbrack_{\bar 3}\to\bar d$, $\lbrack dd\rbrack_{\bar 3}\to\bar u$, $M^-\to e^-$, $M^0\to\nu$
of [PionGap #10](https://github.com/arivero/piongap/issues/10) are placed in long massive
$\mathcal N=2$ multiplets with zero central charge. Every candidate contains states beyond the
targets. The calculation lists them, fixes the normalized transition strengths and shows
which generator can survive electromagnetic gauging.

**Status.** The content of $\Lambda^k(\tfrac12,\tfrac12)$ and of the long multiplets is standard
representation theory. The charge assignment, the strength fractions and the four-arrow
ratios are computed here for this proposal. They are unreviewed. No dynamics is involved.

## 1. Conventions

Before electromagnetic gauging take a global diagonal $X\cong SU(2)$ acting on $(u,d)$ and
$(\nu,e)$, $R=B-L$ and $Q_{\rm em}=I_3^X+R/2$. In the rest frame the four creation operators
$a^\dagger_{\alpha i}=\bar Q_{\alpha i}/\sqrt{2M}$ carry spin and isospin $(\tfrac12,\tfrac12)$,
lower $R$ by one and obey $\lbrace a_A,a_B^\dagger\rbrace=\delta_{AB}$. A base $(j,t)$ of charge
$R_0$ generates grades $k=0,\dots,4$ with $R_k=R_0-k$. The exterior powers are

$$
\Lambda^0=\Lambda^4=(0,0),\qquad \Lambda^1=\Lambda^3=(\tfrac12,\tfrac12),\qquad
\Lambda^2=(1,0)\oplus(0,1),
$$

in $(j,t)$ notation, 16 states in all. The doublet of odd generators has $(\Delta I_3,\Delta R)$
equal to $(+\tfrac12,-1)$ and $(-\tfrac12,-1)$, so $\Delta Q_{\rm em}=0$ and $-1$.

**Both orders.** On grade $k$, $\sum_A a_A^\dagger a_A=k$ and $\sum_A a_A a_A^\dagger=4-k$.
The script checks both operator identities on every multiplet below. A state of grade
$k$ therefore has total raising strength $4-k$ and total lowering strength $k$, in units of
$2M$. The fractions below say where that strength goes.

## 2. The scalar singlet base with $R_0=2$

| grade | $R$ | $(j,t)$ | $Q_{\rm em}$ | identification |
|---|---|---|---|---|
| 0 | 2 | $(0,0)$ | $+1$ | charged scalar |
| 1 | 1 | $(\tfrac12,\tfrac12)$ | $+1,0$ | conjugate lepton doublet |
| 2 | 0 | $(0,1)$ | $+1,0,-1$ | pion triplet |
| 2 | 0 | $(1,0)$ | $0$ | extra neutral vector |
| 3 | $-1$ | $(\tfrac12,\tfrac12)$ | $0,-1$ | $(\nu,e^-)$ |
| 4 | $-2$ | $(0,0)$ | $-1$ | charged scalar |

The multiplet is its own CPT image: grade $k$ carries the conjugate charges of grade $4-k$.
In field language it is one complex scalar of charge one and $R=2$, one Dirac lepton doublet,
one real pion triplet and one real neutral vector, $2+8+3+3=16$. The Dirac doublet needs an
independent Weyl doublet of $R=+1$ with charges $(+1,0)$. This partner contains a
right-handed neutrino.

Each pion has raising strength 2, and all of it reaches the lepton doublet. Each lepton has
lowering strength 3. Exactly $3/2$ goes to the pions and $3/2$ to the extra vector. Half of the
reverse transition therefore ends on a state outside the proposal.

Counting both spin states, $\operatorname{tr}Q_{\rm em}^2=1+2+2+0+2+1=8$. The pions and
leptons carry 4 and the three extra multiplets the other 4.

## 3. Diquarks at one grade and antiquarks at the next

The scalar diquark $[ud]$ is $(0,0)$ with $Q=1/3$. The vector diquarks are $(1,1)$ with
$Q=4/3,1/3,-2/3$. Both have $R=2/3$. One lowering of $R$ gives $R=-1/3$ and
$Q=I_3-1/6$, which is $\bar d$ and $\bar u$ for $(\tfrac12,\tfrac12)$. All counts are per colour
before CPT completion.

| base, diquark grade | states | grade with $R=-1/3$ | extra content |
|---|---|---|---|
| $(0,1)$, grade 2, $R_0=8/3$ | 48 | $(\tfrac12,\tfrac12)+(\tfrac12,\tfrac32)$ | isospin-3/2 fermions $Q=\tfrac43,\tfrac13,-\tfrac23,-\tfrac53$ at grade 3; isospin-2 scalars up to $Q=7/3$ at grade 2 |
| $(1,0)$, grade 2, $R_0=8/3$ | 48 | $(\tfrac12,\tfrac12)+(\tfrac32,\tfrac12)$ | spin-3/2 antiquark doublet at grade 3; spin-1 and spin-2 isosinglets $Q=1/3$ at grade 2; $Q=4/3$ fermions at grade 1 only |
| $(\tfrac12,\tfrac12)$, grade 1, $R_0=5/3$ | 64 | $2(\tfrac12,\tfrac12)+(\tfrac32,\tfrac12)+(\tfrac12,\tfrac32)$ | two antiquark doublets, both exotic fermion branches, $Q=-5/3$ at grades 2–4 |
| $(\tfrac12,\tfrac12)$, grade 3, $R_0=11/3$ | 64 | $(\tfrac12,\tfrac12)$ only | $Q=7/3$ at grades 0–2; spin-3/2 and isospin-3/2 fermions at grade 2 with $R=5/3$ |

The full grade-by-grade content with all charges is printed by the script.

**Where the $+4/3$ and $-5/3$ fermions sit.** With base $(0,1)$ they are the isospin-3/2
partners of the antiquarks at $R=-1/3$. The neutral generator sends $[uu]$ ($Q=4/3$) to the
$Q=4/3$ member, so the charge-four-thirds strength stays inside the multiplet. With base
$(1,0)$ both neutral modes annihilate $[uu]$. The exotic fermions sit at grade 1 and the
spin-3/2 branch at the antiquark grade. The last base keeps a single antiquark doublet at
the next grade and pushes the exotic fermions to $R=5/3$.

**Normalized action in both orders.** Raising strength from a diquark state and the share
reaching the antiquark block:

| case | $[ud]$: total, to $\bar q$ | $(1,1)$: total, to $\bar q$ | $\bar q$ lowering: total, to $[ud]$, to $(1,1)$ |
|---|---|---|---|
| $(0,1)$ or $(1,0)$, grade 2 | 2, all | 2, $2/3$ | 3, $1/2$, $3/2$ |
| $(\tfrac12,\tfrac12)$, grade 1 | 3, all | 3, $1/3$ | 2, $3/8$, $3/8$ |
| $(\tfrac12,\tfrac12)$, grade 3 | 1, all | 1, all | 4, $1/4$, $9/4$ |

Strengths are averaged over the initial states and summed over final states. In the second
row the antiquark block is two-dimensional in multiplicity and the share is the total over
both copies.

## 4. Electromagnetic gauging and the four arrows

The neutral component $a^\dagger_{\alpha,+}$ has $(\Delta I_3,\Delta R,\Delta Q)=(+\tfrac12,-1,0)$
and carries all four arrows. It commutes with $Q_{\rm em}$. The charged component has
$\Delta Q=-1$. If it stayed exact after gauging, it would place a charge $-1$ spinor in the
multiplet of the massless photon. No such state exists, so gauging $Q_{\rm em}$ breaks the
charged generator explicitly at order $e$. Electromagnetic mass splittings, such as
$m_{\pi^\pm}\ne m_{\pi^0}$, then separate the $\mathcal N=1$ submultiplets of the neutral
generator, each of fixed charge. This agrees with the single neutral Weyl charge proposed in
[DualSM #16](https://github.com/arivero/dualsm/issues/16). The vacuum and Ward test for the
surviving charge remains [DualSM #17](https://github.com/arivero/dualsm/issues/17).

With the neutral generator alone, summing over its two spin components and averaging over
the initial spin, the squared strengths in units of $2M$ are

| transition | singlet base | $(0,1)$ or $(1,0)$, grade 2 | $(\tfrac12,\tfrac12)$, grade 1 | $(\tfrac12,\tfrac12)$, grade 3 |
|---|---|---|---|---|
| $M^-\to e^-$ | 2 | | | |
| $M^0\to\nu$ ($\pi^0$ or $V^0$) | 1 | | | |
| $[ud]\to\bar d$ | | 1 | $3/2$ | $1/2$ |
| $[dd]\to\bar u$ | | $2/3$ | $1/3$ | 1 |

The algebra fixes these ratios through isospin Clebsch–Gordan coefficients. A single
normalization of the charge therefore predicts $|M^-\to e^-|^2:|M^0\to\nu|^2=2:1$ and a
base-dependent diquark ratio. Equal strengths for all four arrows are excluded in every case.
The $\pi^+$ has no neutral partner in this multiplet.

**Independent Weyl fields of opposite $R$.** In the diquark multiplets the antiquark states at
$R=-1/3$ have their CPT images in the conjugate multiplet, colour $3$ with $R=+1/3$. A Dirac
mass for $(\bar d,\bar u)$ uses one Weyl doublet from each. In the singlet base both Weyl
doublets sit in the same multiplet at grades 1 and 3, as stated in §2.

## 5. Charge traces before and after projection

Per colour, counting spin states, $\operatorname{tr}Q_{\rm em}^2$ on the full multiplet, on the
targets $(0,0)+(1,1)+$ antiquarks, and on the states that a mass projection must remove:

| case | full | targets | to be lifted |
|---|---|---|---|
| singlet base (colourless) | 8 | 4 | 4 |
| $(0,1)$, grade 2 | $184/3$ | $74/9$ | $478/9$ |
| $(1,0)$, grade 2 | $88/3$ | $74/9$ | $190/9$ |
| $(\tfrac12,\tfrac12)$, grade 1 | $448/9$ | $28/3$ | $364/9$ |
| $(\tfrac12,\tfrac12)$, grade 3 | $832/9$ | $74/9$ | $758/9$ |

The target value $74/9$ is $1/9$ from $[ud]$, $7$ from the vector diquarks and $10/9$ from one
antiquark doublet. The base $(1,0)$ carries the least extra charge and the only spectrum with
all charges in $\lbrace\tfrac43,\tfrac13,-\tfrac23\rbrace$. Its price is a spin-3/2 antiquark and a
spin-2 diquark.

## 6. What stays open

The representations, their extra states and the normalized strengths are now fixed. The
mechanism that lifts the extra states while keeping the target masses, the electromagnetic
splitting inside each $\mathcal N=1$ submultiplet, and a stationary vacuum with the neutral
generator are the open steps. They are tracked in DualSM #17 and in
[ChatPublic #13](https://github.com/arivero/chatpublic/issues/13).

## Reproduction

Run `python3 check_n2_transitions.py` with NumPy. It builds the 16-state Fock space with
Jordan–Wigner operators, checks the anticommutators and both number operators, tensors each
base, separates grades and joint $(J^2,I^2)$ eigenspaces, and evaluates the strengths and
traces above with assertions.
