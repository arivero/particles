"""Decompose N=2 long multiplets for the quark-lepton arrows. Python 3, NumPy.

Rest frame, zero central charge, four creation modes a^dagger_{alpha i} with
spin and isospin (1/2, 1/2), {a_A, a_B^dagger} = delta_AB (that is Q/sqrt(2M)).
Grade k = number of modes filled; R_k = R_0 - k, Q_em = I_3 + R/2.
Each base (j, t) is tensored with the 16-state Fock space.
"""
from fractions import Fraction as Fr
from itertools import product

import numpy as np

HALF = Fr(1, 2)


def spin_matrices(j2):
    """(Jx, Jy, Jz) for spin j = j2/2, basis m = j, j-1, ..., -j."""
    j = j2/2
    ms = [j - n for n in range(j2 + 1)]
    jz = np.diag(ms).astype(complex)
    jp = np.zeros((j2 + 1, j2 + 1), complex)
    for n in range(1, j2 + 1):
        m = ms[n]
        jp[n - 1, n] = np.sqrt(j*(j + 1) - m*(m + 1))
    jm = jp.conj().T
    return (jp + jm)/2, (jp - jm)/(2j), jz


# Fock space of four modes A = (alpha, i), alpha, i in {0: +1/2, 1: -1/2}.
MODES = [(al, i) for al in (0, 1) for i in (0, 1)]
NF = 16


def creation(a_index):
    """Jordan-Wigner creation operator on 16 occupation states."""
    op = np.zeros((NF, NF))
    for s in range(NF):
        if not (s >> a_index) & 1:
            sign = (-1)**bin(s & ((1 << a_index) - 1)).count("1")
            op[s | (1 << a_index), s] = sign
    return op


ADAG = [creation(n) for n in range(4)]
A = [x.T for x in ADAG]
SIG = spin_matrices(1)
FOCK_SPIN = [sum(ADAG[MODES.index((al, i))] @ A[MODES.index((be, i))]*SIG[c][al, be]
                 for al in (0, 1) for be in (0, 1) for i in (0, 1)) for c in range(3)]
FOCK_ISO = [sum(ADAG[MODES.index((al, i))] @ A[MODES.index((al, k))]*SIG[c][i, k]
                for al in (0, 1) for i in (0, 1) for k in (0, 1)) for c in range(3)]
GRADE = np.array([bin(s).count("1") for s in range(NF)])


def label(x):
    """Return 2j from the Casimir eigenvalue j(j+1)."""
    return int(round(np.sqrt(1 + 4*x) - 1))


class Multiplet:
    def __init__(self, j2, t2):
        ds, dt = j2 + 1, t2 + 1
        self.base = (j2, t2)
        bs, bt = spin_matrices(j2), spin_matrices(t2)
        eb = np.eye(ds*dt)
        ef = np.eye(NF)
        self.J = [np.kron(np.kron(bs[c], np.eye(dt)), ef) + np.kron(eb, FOCK_SPIN[c])
                  for c in range(3)]
        self.I = [np.kron(np.kron(np.eye(ds), bt[c]), ef) + np.kron(eb, FOCK_ISO[c])
                  for c in range(3)]
        self.adag = [np.kron(eb, x) for x in ADAG]
        self.grade = np.tile(GRADE, ds*dt)
        self.dim = ds*dt*NF
        self.blocks = self._decompose()

    def _decompose(self):
        """Joint eigenspaces of grade, J^2, I^2: dict (k, 2j, 2t) -> orthonormal columns."""
        j2op = sum(x @ x for x in self.J)
        i2op = sum(x @ x for x in self.I)
        out = {}
        for k in range(5):
            idx = np.flatnonzero(self.grade == k)
            emb = np.eye(self.dim)[:, idx]
            # generic combination separates the joint eigenvalues
            h = emb.T @ (j2op + np.pi*i2op) @ emb
            w, v = np.linalg.eigh(h)
            vecs = emb @ v
            for val in np.unique(np.round(w, 8)):
                cols = vecs[:, np.isclose(w, val, atol=1e-6)]
                jj = np.real(np.diag(cols.conj().T @ j2op @ cols)).mean()
                ii = np.real(np.diag(cols.conj().T @ i2op @ cols)).mean()
                out[(k, label(jj), label(ii))] = cols
        return out

    def table(self, r0):
        rows = []
        for (k, j2, t2), cols in sorted(self.blocks.items()):
            mult = cols.shape[1]//((j2 + 1)*(t2 + 1))
            r = r0 - k
            charges = [Fr(t2, 2) - n + r/2 for n in range(t2 + 1)]
            rows.append((k, j2, t2, mult, r, charges))
        return rows

    def neutral(self, src, i3, dst):
        """Average over the I3=i3 states of src of sum_alpha ||P_dst a^dag_(alpha,+) psi||^2.

        The modes with isospin +1/2 carry Delta I3 = +1/2, Delta R = -1, Delta Q = 0.
        """
        s, d = self.blocks[src], self.blocks[dst]
        w, v = np.linalg.eigh(s.conj().T @ self.I[2] @ s)
        sub = s @ v[:, np.isclose(w, i3)]
        ops = [self.adag[MODES.index((al, 0))] for al in (0, 1)]
        return sum(np.linalg.norm(d.conj().T @ op @ sub)**2 for op in ops)/sub.shape[1]

    def strength(self, src, dst, lower=False):
        """Average over src states of sum_A ||P_dst a_A^(dagger) psi||^2."""
        s, d = self.blocks[src], self.blocks[dst]
        ops = [x.T for x in self.adag] if lower else self.adag
        tot = sum(np.linalg.norm(d.conj().T @ op @ s)**2 for op in ops)
        return tot/s.shape[1]


def trq2(rows, keep=None):
    total = Fr(0)
    for k, j2, t2, mult, r, charges in rows:
        if keep is None or (k, j2, t2) in keep:
            total += mult*(j2 + 1)*sum(q*q for q in charges)
    return total


def show(name, m, r0):
    rows = m.table(r0)
    print(f"\n{name}: base (j,t)=({Fr(m.base[0],2)},{Fr(m.base[1],2)}), R0={r0}, "
          f"{m.dim} states")
    for k, j2, t2, mult, r, charges in rows:
        q = ",".join(str(c) for c in charges)
        print(f"  grade {k}  R={str(r):>5}  {mult}x(j,t)=({Fr(j2,2)},{Fr(t2,2)})  Q: {q}")
    return rows


def check_number_operators(m):
    """Both orders: sum a^dag a = k and sum a a^dag = 4-k on grade k."""
    n_op = sum(x @ x.T for x in m.adag)
    nbar = sum(x.T @ x for x in m.adag)
    assert np.allclose(n_op, np.diag(m.grade))
    assert np.allclose(nbar, np.diag(4 - m.grade))


# 2. Diquarks (0,0)+(1,1) at grade k with R=2/3, antiquarks (1/2,1/2) at k+1.
def diquark_case(name, j2, t2, k):
    m = Multiplet(j2, t2)
    check_number_operators(m)
    rows = show(name, m, Fr(2, 3) + k)
    labels = {(g, a, b): mult for g, a, b, mult, *_ in rows}
    assert labels.get((k, 0, 0)) and labels.get((k, 2, 2)) and labels.get((k + 1, 1, 1))
    targets = {(k, 0, 0), (k, 2, 2), (k + 1, 1, 1)}
    for src in ((k, 0, 0), (k, 2, 2)):
        tot = 4 - k
        aq = m.strength(src, (k + 1, 1, 1))
        print(f"  a^dag from {src}: total {tot}, onto antiquarks {aq:.6f}"
              f" (fraction {aq/tot:.6f})")
    tot = k + 1
    for dst in ((k, 0, 0), (k, 2, 2)):
        val = m.strength((k + 1, 1, 1), dst, lower=True)
        print(f"  a from antiquark onto {dst}: {val:.6f} of {tot} (fraction {val/tot:.6f})")
    exotic = [(g, a, b, c) for g, a, b, mult, r, ch in rows for c in ch
              if a % 2 and c in (Fr(4, 3), Fr(-5, 3))]
    spin32 = [(g, a, b) for g, a, b, *_ in rows if a == 3]
    print(f"  fermions with Q=4/3 or -5/3 (grade, 2j, 2t, Q): {exotic}")
    print(f"  spin-3/2 blocks (grade, 2j, 2t): {spin32}")
    full, kept = trq2(rows), trq2(rows, targets)
    print(f"  tr Q^2 per colour: full {full}, targets {kept}, others {full - kept}")
    neut = (m.neutral((k, 0, 0), 0, (k + 1, 1, 1)), m.neutral((k, 2, 2), -1, (k + 1, 1, 1)))
    print(f"  neutral generator: [ud] -> dbar {neut[0]:.6f}, [dd] -> ubar {neut[1]:.6f}")
    return m, rows, neut, (full, kept)


EXPECTED = {"(0,1) grade 2": ((1, Fr(2, 3)), (Fr(184, 3), Fr(74, 9))),
            "(1,0) grade 2": ((1, Fr(2, 3)), (Fr(88, 3), Fr(74, 9))),
            "(1/2,1/2) grade 1": ((Fr(3, 2), Fr(1, 3)), (Fr(448, 9), Fr(28, 3))),
            "(1/2,1/2) grade 3": ((Fr(1, 2), 1), (Fr(832, 9), Fr(74, 9)))}


def main():
    for p, q in product(range(4), repeat=2):
        anti = A[p] @ ADAG[q] + ADAG[q] @ A[p]
        assert np.allclose(anti, np.eye(NF)*(p == q))

    # 1. Scalar singlet base, R0 = 2: pions, lepton doublet, vector, R = +-2 scalars.
    singlet = Multiplet(0, 0)
    check_number_operators(singlet)
    rows = show("Scalar singlet", singlet, Fr(2))
    assert [(k, j2, t2) for k, j2, t2, *_ in rows] == [
        (0, 0, 0), (1, 1, 1), (2, 0, 2), (2, 2, 0), (3, 1, 1), (4, 0, 0)]
    pion, vector, lepton = (2, 0, 2), (2, 2, 0), (3, 1, 1)
    up_pi = singlet.strength(pion, lepton)
    up_v = singlet.strength(vector, lepton)
    down_pi = singlet.strength(lepton, pion, lower=True)
    down_v = singlet.strength(lepton, vector, lower=True)
    print(f"  pion -> lepton {up_pi:.6f}, vector -> lepton {up_v:.6f}")
    print(f"  lepton -> pion {down_pi:.6f}, lepton -> vector {down_v:.6f}")
    assert np.isclose(up_pi, 2) and np.isclose(up_v, 2)
    assert np.isclose(down_pi, 1.5) and np.isclose(down_v, 1.5)
    full, kept = trq2(rows), trq2(rows, {pion, lepton})
    print(f"  tr Q^2 full {full}, pions+leptons {kept}, others {full - kept}")
    assert (full, kept) == (8, 4)

    # Neutral and charged supercharge components (Delta I3, Delta R, Delta Q).
    for di3, name in ((HALF, "neutral"), (-HALF, "charged")):
        print(f"  {name} generator: Delta I3={di3}, Delta R=-1, Delta Q={di3 - HALF}")
    NEUTRAL = {"pi- -> e-": singlet.neutral(pion, -1, lepton),
               "pi0 -> nu": singlet.neutral(pion, 0, lepton),
               "pi+ -> any": singlet.neutral(pion, 1, lepton),
               "V0 -> nu": singlet.neutral(vector, 0, lepton)}
    print("  neutral generator only:", {k: round(float(v), 6) for k, v in NEUTRAL.items()})
    assert np.allclose(list(NEUTRAL.values()), [2, 1, 0, 1])

    cases = {}
    cases["(0,1) grade 2"] = diquark_case("Base (0,1), diquarks at grade 2", 0, 2, 2)
    cases["(1,0) grade 2"] = diquark_case("Base (1,0), diquarks at grade 2", 2, 0, 2)
    cases["(1/2,1/2) grade 1"] = diquark_case("Base (1/2,1/2), diquarks at grade 1", 1, 1, 1)
    cases["(1/2,1/2) grade 3"] = diquark_case("Base (1/2,1/2), diquarks at grade 3", 1, 1, 3)
    for key, (m, _, neut, traces) in cases.items():
        assert m.dim == (48 if key.startswith("(0") or key.startswith("(1,") else 64)
        assert np.allclose(neut, [float(x) for x in EXPECTED[key][0]])
        assert traces == EXPECTED[key][1]
    print("\nAll N=2 multiplet checks pass")


if __name__ == "__main__":
    main()
