"""Reproduce the 84-, 90- and 78-state tests. Python 3, NumPy, fixed seed."""
from fractions import Fraction
from itertools import combinations

import numpy as np

rng = np.random.default_rng(20261211)


def random_matrix(n, m):
    return rng.normal(size=(n, m)) + 1j*rng.normal(size=(n, m))


def unitary(n):
    return np.linalg.qr(random_matrix(n, n))[0]


def adj(a):
    return a.conj().T


def masses(a):
    return np.linalg.svd(a, compute_uv=False)[::-1]


def count(spectrum, tau):
    return 2*int(np.count_nonzero(spectrum <= tau))


def top(h, y):
    """Right-handed labels for the projector. The mass term uses Weyl congruence."""
    if h.shape != (2,) or y.shape != (3, 3) or np.linalg.matrix_rank(y) != 1:
        raise ValueError("Expected a Higgs doublet and a rank-one up matrix")
    ht = np.array([h[1].conjugate(), -h[0].conjugate()])
    a = np.kron(np.kron(ht[:, None], y), np.eye(3))
    mat = np.zeros((48, 48), complex)
    mat[:18, 18:27] = a
    mat[18:27, :18] = a.T
    h2 = np.vdot(h, h).real
    if h2 == 0:
        return None, mat, 0.0
    y2 = np.vdot(y, y).real
    p = np.zeros_like(mat)
    p[:18, :18] = np.kron(np.kron(np.outer(ht, ht.conj())/h2, y@adj(y)/y2), np.eye(3))
    p[18:27, 18:27] = np.kron(adj(y)@y/y2, np.eye(3))
    assert np.allclose(a@adj(a), h2*y2*p[:18, :18])
    assert np.allclose(adj(a)@a, h2*y2*p[18:27, 18:27])
    return p, mat, np.sqrt(h2*y2)


def root(d, rho):
    # Positive solution of t(t+rho)=d^2 without subtractive cancellation.
    return 2*d*d/(np.hypot(rho, 2*d)+rho)


def neutral(d, r):
    assert np.allclose(r, r.T)
    return np.block([[np.zeros_like(r), d], [d.T, r]])


def certify(d, r):
    small, delta = masses(d)[[0, -1]]
    rho, big = masses(r)[[0, -1]]
    if small <= 0 or rho <= 0 or delta >= np.sqrt(2)*rho:
        raise ValueError("No two-plateau certificate under these hypotheses")
    m = neutral(d, r)
    s = masses(m)
    assert np.allclose(np.linalg.det(m), -np.linalg.det(d)**2)
    inv = np.linalg.inv(d)
    assert np.allclose(np.linalg.inv(m),
                       np.block([[-inv.T@r@inv, inv.T], [inv, np.zeros_like(d)]]))
    lo, hi = root(small, big), root(delta, rho)
    atol = 2.e-12*max(1., big)
    assert lo-atol <= s[0] and s[2] <= hi+atol
    assert rho-atol <= s[3] and s[5] <= big+root(delta, big)+atol
    assert small**2/(big+small) <= s[0]+atol and s[2] <= delta**2/rho+atol
    assert rho-delta <= s[3]+atol and s[5] <= big+delta+atol
    all_slots = np.r_[np.zeros(42), s]
    assert [count(all_slots, t) for t in (lo/2, (hi+rho)/2, big+delta+1)] == [84, 90, 96]
    return np.array([small, delta, rho, big, lo, s[0], s[2], hi, s[3], s[5]])


def check():
    eye = np.eye(3)
    y = np.diag([0., 0., 1.])
    p, zero, mt = top(np.zeros(2), y)
    assert p is None and mt == 0 and not zero.any()
    aligned = certify(eye, 100*eye)
    assert np.allclose(aligned[[5, 6, 8, 9]], [root(1, 100)]*2+[100+root(1, 100)]*2)
    assert count(np.r_[np.zeros(42), masses(neutral(0*eye, 100*eye))], 0) == 90
    # All entries large, one tiny singular value.
    bad = 1000*np.ones((3, 3)) + np.diag([0., 1.e-6, 10.])
    assert np.min(np.abs(bad)) >= 1000 and masses(bad)[0] < 1.e-6
    try:
        certify(eye, bad)
    except ValueError:
        pass
    else:
        raise AssertionError("Invalid heavy-scale inference")
    print("Bad sterile block, smallest singular value", masses(bad)[0])
    print("d delta rho Rmax lower s1 s3 upper s4 s6")
    print("aligned", aligned)
    for i in range(100):
        h = random_matrix(2, 1)[:, 0]
        y = random_matrix(3, 1)@random_matrix(1, 3)
        p, mat, mt = top(h, y)
        assert np.allclose(adj(p), p) and np.allclose(p@p, p)
        assert np.linalg.matrix_rank(p) == 6
        assert np.allclose(masses(mat), [0]*42+[mt]*6)
        u, v, w = unitary(2), unitary(3), unitary(3)
        u[:, 0] /= np.linalg.det(u)
        change = np.eye(48, dtype=complex)
        change[:18, :18] = np.kron(np.kron(u, v), eye)
        change[18:27, 18:27] = np.kron(w, eye)
        pp, _, _ = top(u@h, v@y@adj(w))
        assert np.allclose(pp, change@p@adj(change))
        e = random_matrix(48, 48)
        e = e+e.T
        eps = mt*(.05+.43*i/99)
        e *= eps/np.linalg.norm(e, 2)
        s = masses(mat+e)
        assert s[41] <= eps+1.e-10 and s[42] >= mt-eps-1.e-10
        assert count(s, mt/2) == 84
        a, b, c = (unitary(3) for _ in range(3))
        d = a@np.diag([.25, .6, 1.])@adj(b)
        r = c@np.diag([1.1 if i % 2 else 4., 7., 13.])@c.T
        assert np.linalg.norm(d@r-r@d) > 1.e-4
        stats = certify(d, r)
        if i < 2:
            print("mixed", stats)
            print("top mt, ||E||, largest light, smallest heavy", mt, np.linalg.norm(e, 2), s[41], s[42])
    # Simultaneous rank-one top and sterile hierarchy, three light neutrinos.
    tau = .5
    both = np.r_[np.zeros(36), np.full(6, 5.), masses(neutral(eye, 100*eye))]
    assert [count(both, t) for t in [tau, 10, 101]] == [78, 90, 96]
    up, down, lepton = Fraction(2, 3), Fraction(1, 3), Fraction(1)
    total = 36*up**2+36*down**2+12*lepton**2
    traces = total, total-12*up**2, total
    assert traces == (32, Fraction(80, 3), 32)
    assert all(int(9*q) % 21 for q in traces[1:])
    for w in ((1, 0, 0, 0), (1, 2, 3, 5)):
        weights = [0, *w, *(-a for a in w)]
        assert sum(sum(c)**2 for c in combinations(weights, 3)) == 21*sum(a*a for a in weights)
    print("Charge traces", *traces)
    print("100 complex trials passed")


if __name__ == "__main__":
    check()
