"""Exact leakage spectra, then independent mixed-state tests. SymPy and NumPy."""
from math import comb

import numpy as np
import sympy as sp

R = sp.Rational


def mode(n):
    a = sp.zeros(16)
    for k in range(16):
        if not (k >> n) & 1:
            a[k | (1 << n), k] = (-1)**((k % (1 << n)).bit_count())
    return a


adag = [mode(i) for i in range(4)]
number = [a*a.T for a in adag]


def casimir(j, t, spin):
    # Unnormalized base spin states with squared norms binomial(2j,k).
    d = j if spin else t
    up, down = sp.zeros(d+1), sp.zeros(d+1)
    for n in range(d):
        up[n, n+1], down[n+1, n] = d-n, n+1
    z = sp.diag(*(R(d, 2)-n for n in range(d+1)))
    kron = sp.kronecker_product
    base = (lambda a: kron(a, sp.eye(t+1))) if spin else (lambda a: kron(sp.eye(j+1), a))
    pairs = [(0, 2), (1, 3)] if spin else [(0, 1), (2, 3)]
    f = sum((adag[a]*adag[b].T for a, b in pairs), sp.zeros(16))
    fz = sum((number[a]-number[b] for a, b in pairs), sp.zeros(16))/2
    joint = lambda a, b: kron(base(a), sp.eye(16)) + kron(base(sp.eye(d+1)), b)
    Z = joint(z, fz)
    return joint(down, f.T)*joint(up, f) + Z*(Z+sp.eye(Z.rows))


def spectral(a, val):
    p = eye = sp.eye(a.rows)
    assert val in a.eigenvals()
    for x in a.eigenvals():
        if x != val:
            p = p*(a-x*eye)/(val-x)
    return p


def spec(a):
    return {v: m for v, m in a.eigenvals().items() if v}


def exact(j, t, k, spin, charge):
    # j,t are twice the base spins. Keep every state in one electric sector.
    r = R(2) if not (j or t) else k+R(2, 3)
    idx = [i for i in range(16*(j+1)*(t+1))
           if R(t, 2)-(i//16) % (t+1)+r/2-(i & 10).bit_count() == charge]
    eye = sp.eye(len(idx))
    metric = sp.diag(*(comb(j, i//(16*(t+1)))*comb(t, (i//16) % (t+1)) for i in idx))
    J, I = [casimir(j, t, s).extract(idx, idx) for s in (True, False)]
    ops = [sp.kronecker_product(sp.eye((j+1)*(t+1)), adag[a]).extract(idx, idx)
           for a in (0, 2)]

    def block(g, a, b):
        grade = sp.diag(*(int((i % 16).bit_count() == g) for i in idx))
        P = grade*spectral(J, a*(a+1))*spectral(I, b*(b+1))
        assert P*P == P and metric*P == P.T*metric
        return P

    def response(P):
        return sum((a.T*P*a+a*P*a.T for a in ops), sp.zeros(len(idx)))

    S = block(k, spin, spin if j or t else 1)
    full = block(k+1, R(1, 2), R(1, 2))
    image = full*response(S)*full
    E = image*2/image.trace()
    assert S.trace() == 2*spin+1 and E*E == E and E.trace() == 2
    assert metric*E == E.T*metric
    T = S+E
    U = eye-T
    strengths = (image.trace()/S.trace(), image.trace()/2)
    a, b = [U*response(p)*U for p in (S, E)]
    assert a*b == sp.zeros(len(idx))
    assert T*response(U)*T == (2-strengths[0])*S + (2-strengths[1])*E
    assert (a+b).trace() == 2*T.trace()-2*image.trace()
    result = (*strengths, max(spec(a), default=0), max(spec(b), default=0))
    print((j, t), k, charge, 'strengths, high maxima', result, 'spectra', spec(a), spec(b))
    return result


def pure():
    assert exact(0, 0, 2, 0, -1) == (2, 1, 0, 2)
    assert exact(0, 0, 2, 0, 0) == (1, R(1, 2), R(1, 2), 1)
    data = [
        ((0, 2, 2), (1, R(1, 2), R(1, 2), R(4, 3)), (R(2, 3), 1, R(3, 2), R(4, 3))),
        ((2, 0, 2), (1, R(1, 2), R(1, 2), 1), (R(2, 3), 1, 1, R(2, 3))),
        ((1, 1, 1), (R(3, 2), R(3, 4), R(1, 4), R(4, 3)), (R(1, 3), R(1, 2), 1, R(2, 3))),
        ((1, 1, 3), (R(1, 2), R(1, 4), R(3, 4), 1), (1, R(3, 2), R(3, 2), 1)),
    ]
    for base, d, u in data:
        assert exact(*base, 0, R(1, 3)) == d
        assert exact(*base, 1, R(-2, 3)) == u
        assert d[0] + R(3, 2)*u[0] == 2


def direct(A, B):
    a, b = len(A), len(B)
    zeros = np.zeros((a, b))
    return np.block([[A, zeros], [zeros.T, B]])


def physical_columns(model, k, spin):
    """Orthonormal columns. Fix relative phases using isospin and spin raising."""
    from check_neutral_mass import eigenspace, projector
    m = model.m
    q = 1/3 - spin
    source = eigenspace(m.blocks[k, 2*spin, 2*spin], model.q, q)
    top = eigenspace(source, m.J[2], spin)
    S = [top]
    for _ in range(2*spin):
        state = (m.J[0]-1j*m.J[1])@S[-1]
        S.append(state/np.linalg.norm(state))
    S = np.hstack(S)
    dst = eigenspace(m.blocks[k+1, 1, 1], model.q, q)
    top = projector(dst)@model.create[spin]@top
    top /= np.linalg.norm(top)
    V = np.hstack([top, (m.J[0]-1j*m.J[1])@top])
    if spin:
        _, d = physical_columns(model, k, 0)
        phase = np.trace(V.conj().T@(m.I[0]-1j*m.I[1])@d)/2
        assert abs(abs(phase)-1) < 1e-10
        S, V = phase*S, phase*V
    return S, V


def mixed_columns(models, spin, p):
    """Source and common endpoint columns saturating the amplitude bound."""
    s0, v0 = physical_columns(models[0], 2, spin)
    s1, v1 = physical_columns(models[1], 1, spin)
    f0, f1 = [(1, 3/2), (2/3, 1/3)][spin]
    f = (1-p)*f0 + p*f1
    S = np.vstack((np.sqrt((1-p)*f0)*s0, np.sqrt(p*f1)*s1))/np.sqrt(f)
    V = np.vstack((np.sqrt(1-p)*v0, np.sqrt(p)*v1))
    return S, V, f


def mixture(models, spin, p, gap2):
    from check_neutral_mass import projector
    ops = [direct(a, b) for a, b in zip(models[0].create, models[1].create)]
    S, V, f = mixed_columns(models, spin, p)
    T = projector(S)+projector(V)
    identity = np.eye(len(T))
    assert np.allclose(T@T, T)
    for a, b in zip((*models[0].m.J, models[0].q), (*models[1].m.J, models[1].q)):
        O = direct(a, b)
        assert np.allclose(T@O, O@T)
    observed = sum(np.linalg.norm(V.conj().T@o@S)**2 for o in ops)/S.shape[1]
    assert abs(observed-f) < 1e-10
    # Compute the full quadratic response directly in the original CAR basis.
    M = 3*identity+np.sqrt(gap2)*(identity-T)
    comms = [M@o-o@M for a in ops for o in (a, a.T)]
    W = sum(c.conj().T@c for c in comms)
    return V, observed, np.linalg.eigvalsh(W)[-1]


def mixed():
    from check_neutral_mass import Neutral, F
    models = [Neutral((2, 0), F(8, 3)), Neutral((1, 1), F(5, 3))]
    up = direct(*(m.m.I[0]+1j*m.m.I[1] for m in models))
    for r, p, optimum in [(1, 2/7, 10/7), (7/6, 2/3, 14/9),
                          (8/9, 0, 4/3), (34/27, 6/7, 34/21)]:
        vd, d, D = mixture(models, 0, p, r)
        vu, u, U = mixture(models, 1, p, 1)
        assert np.allclose(vd, up@vu)
        assert abs(d+1.5*u-2) < 1e-10
        assert abs(max(D, U)-optimum) < 1e-10
        print('gap ratio squared, strengths, response', r, d, u, max(D, U))
    vd, d, D = mixture(models, 0, 2/3, 1)
    vu, u, U = mixture(models, 1, 0, 1)
    assert not np.allclose(vd, up@vu)
    assert abs(max(D, U)-4/3) < 1e-10
    eta2 = np.linalg.norm(vd.conj().T@up@vu)**2/2
    assert abs(eta2-1/3) < 1e-10
    assert d+1.5*u <= 2+np.sqrt(1-eta2)
    assert max(D, U) >= (10-2*np.sqrt(1-eta2))/7
    print('Independent doublet lines', d, u, max(D, U), 'isospin overlap squared', eta2)


if __name__ == '__main__':
    pure()
    mixed()
