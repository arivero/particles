## Introduction
The idea of this project is to collect my own views on possible paths beyond the standard model,
predicting some of the content that currently looks ad-hoc

Plan is to include an heterogenous mix of references to preprints and [blog](https://a.rivero.nom.es/) entries,
and go refining the explanation of its content, so while in principle it starts 
as a continuation and extension of my [old research page](/blog/research/), the ideal final product should be
self contained, I hope. 

## Technologies 

### Non commutative geometry

### String theory

## Space dimensions
As we know the answer, it is very easy to speculate about things that happens where d=3,
or just cases where the number 3 appears.

On other hand, the content of supergravity, and thus of string theory, have some objects with
a natural split in 4+7 dimensions, or 7+4... they come in dual pairs.

## masses
### empirical formulae
Koide formula for leptons is not really empirical, it is deriver from an abandoned model of preons. But that is
the formula for charged leptons. We have found it to be good enough for quark sequences, and then a main
idea is that it could be justified by some other kind of composites.

[Four relations for five flavours](five-flavours.md) gives the common-scale mass ratios and the Cabibbo angle in terms of $m_b/m_s$. A five-cycle on the endpoint responses gives a conditional way to fix the remaining angle. [PDF](five-flavours.pdf) · [Reproduce the calculation](check_five_flavours.py)

### dual from strings

[blog:Notes on 84](/blog/recopilando-y-poniendo-orden-en-84/)

Supergravity, or the M-theory, contains two dual objects of 84 components: the Ramond fields of the M2-brane and the M5-brane. 
With three sterile neutrinos the free quadratic theory has 96 on-shell fermion states. Turning on only a rank-one top Yukawa leaves 84 massless states. Three sterile Majorana masses alone leave 90. A full-rank neutrino Dirac block gives an 84-state kernel in the neutral-only mass limit and a 90-state band between the light and heavy thresholds.

[Which fermion masses leave 84 states?](mass-bands.md) derives the projectors, mass bounds and electric-charge test for the geometric proposal. [PDF](mass-bands.pdf) · [Reproduce the matrix examples](check_mass_bands.py)

[How much does electric charge mix the geometric 84?](charge-mixing.md) gives the sharp mixing bound inside a 128-dimensional spinor. An independent family symmetry protects the neutral 84 and requires three equal Dirac masses. [PDF](charge-mixing.pdf) · [Exact checks](check_charge_mixing.py)

So it would be very interesting to produce a mass protection symmetry related to the Ramond fields, where the duality
should translate to one or other kind of mass terms.

### quark and lepton transitions in one N=2 multiplet

[Which states complete the N=2 quark and lepton transitions?](n2-transitions.md) places the four arrows $[ud]\to\bar d$, $[dd]\to\bar u$, $M^-\to e^-$, $M^0\to\nu$ in long massive N=2 multiplets with $R=B-L$. Every candidate needs extra states; only the neutral supercharge survives electromagnetic gauging, and it fixes the ratio $|M^-\to e^-|^2:|M^0\to\nu|^2=2:1$. New calculation, unreviewed. [PDF](n2-transitions.pdf) · [Reproduce](check_n2_transitions.py)

[Which extra states can an exact neutral charge lift?](neutral-mass.md) gives the smallest invariant spaces for the four arrows, including the adjoints, and bounds the breaking required to remove the partners. [PDF](neutral-mass.pdf) · [Checks](check_neutral_mass.py)

[How much breaking must one state see?](neutral-response.md) derives the smallest possible maximum response. For equal diquark gaps a mixture with one common antiquark doublet predicts a $2:1$ strength ratio at the optimum. [PDF](neutral-response.pdf) · [Checks](check_response.py)

[What does the two-to-one response count?](source-response.md) connects the diquark strengths to the repeated rows in the five-flavour calculation. Three scalar shifts leave the number of channels ambiguous. A spin probe resolves the antisymmetric combination with strength $4/7$ at the equal-gap minimum. [PDF](source-response.pdf) · [Checks](check_source_response.py)

## number of generations

the sBootstrap justifies it.

## symmetry group
the sBootstrap idea invites to generate groups bigger than $SO(30)$ and there is the problem of introducing chirality.
Perhaps 

$$SO(32) \longleftrightarrow E_8 \times E_8 $$ 

is the way to relate chiral and not chiral

## other ideas

## References

This is for standard references, i.e. papers not from me, published

@article{RevModPhys.50.721,
  title = {Color embeddings, charge assignments, and proton stability in unified gauge theories},
  author = {Gell-Mann, M. and Ramond, P. and Slansky, R.},
  journal = {Rev. Mod. Phys.},
  volume = {50},
  issue = {4},
  pages = {721--744},
  numpages = {0},
  year = {1978},
  month = {Oct},
  publisher = {American Physical Society},
  doi = {10.1103/RevModPhys.50.721},
  url = {https://link.aps.org/doi/10.1103/RevModPhys.50.721}
}

