"""Source and spin correlators of the common-doublet mixtures. NumPy and SymPy."""
import numpy as np
import sympy as sp

from check_neutral_mass import F, Neutral, projector
from check_response import direct, mixed_columns

a = sp.Matrix([1, -1, 0])
b = sp.Matrix([0, 1, -1])
R = sp.Rational


def kernel(d, u):
    return d*a*a.T + u*b*b.T


def ratio(H, metric=None):
    L = H if metric is None else metric.inv()*H
    return sp.factor((L*L).trace()/L.trace()**2)


def exact():
    d, u = sp.symbols("d u", positive=True)
    K = ratio(kernel(d, u))
    assert sp.cancel(6*(d+u)**2*(K-R(2, 3)) - (d-2*u)*(2*d-u)) == 0
    L = kernel(2, 1)
    assert L.trace() == 6 and (L*L).trace() == 24
    assert L.eigenvals() == {0: 1, 3+sp.sqrt(3): 1, 3-sp.sqrt(3): 1}
    assert ratio(L) == R(2, 3)
    assert ratio(kernel(2, 3)) == R(16, 25)
    assert ratio(L, sp.diag(1, 4, 3)) == R(985, 1369)

    A = sp.Matrix.vstack(a.T, a.T, b.T)
    B = sp.Matrix.vstack(sp.sqrt(2)*a.T, b.T)
    V = sp.Matrix([[1/sp.sqrt(2), 0], [1/sp.sqrt(2), 0], [0, 1]])
    n = sp.Matrix([1, -1, 0])/sp.sqrt(2)
    assert V.T*V == sp.eye(2) and V*V.T+n*n.T == sp.eye(3)
    assert V*B == A and A.T*A == B.T*B == L
    assert A.T*n == sp.zeros(3, 1) and A.rank() == B.rank() == 2
    assert A*sp.ones(3, 1) == sp.zeros(3, 1)
    assert B*sp.ones(3, 1) == sp.zeros(2, 1)
    C = sp.Matrix(2, 2, sp.symbols("c0:4"))
    g = sp.Symbol("g")
    full = V*C*V.T + g*n*n.T
    assert sp.simplify(A.T*full*A - B.T*C*B) == sp.zeros(3)
    assert (n.T*full*n)[0, 0].expand() == g
    print("traces, K, spin sum, projector metric", L.trace(), (L*L).trace(),
          ratio(L), ratio(kernel(2, 3)), ratio(L, sp.diag(1, 4, 3)))
    print("Channel dimensions, left nullities", [(M.rows, M.rows-M.rank()) for M in (A, B)])

    r, p = sp.symbols("r p", positive=True)
    D, U = 1+p/2, (2-p)/3
    crossing, = sp.solve(r*(2-D/2)-(2-U), p)
    optimum_ratio = (D/U).subs(p, crossing)
    assert sp.cancel(optimum_ratio - (3*r-1)/(2-r)) == 0
    assert sp.diff(optimum_ratio, r).subs(r, 1) == 5
    assert sp.expand((6-2*D)+(10-6*U)) == 10+p
    for gap2, expected in [(1, (R(2, 7), R(8, 7), R(4, 7), R(10, 7), R(2, 3))),
                           (R(7, 6), (R(2, 3), R(4, 3), R(4, 9), R(14, 9), R(23, 32)))]:
        weight = crossing.subs(r, gap2)
        d0, u0 = D.subs(p, weight), U.subs(p, weight)
        assert d0+3*u0/2 == 2 and gap2*(2-d0/2) == 2-u0
        assert (weight, d0, u0, 2-u0, ratio(kernel(d0, u0))) == expected


def close(x, y):
    np.testing.assert_allclose(x, y, atol=1e-10, rtol=0)


def fock(models, gap2, p, d, u, cost):
    """Build both charges on one Fock space. Derive each column by a commutator."""
    ops = [direct(*pair) for pair in zip(*(m.create for m in models))]
    q = direct(*(m.q for m in models))
    jz = direct(*(m.m.J[2] for m in models))
    up = direct(*(m.m.I[0]+1j*m.m.I[1] for m in models))
    SD, ED, _ = mixed_columns(models, 0, p)
    SU, EU, _ = mixed_columns(models, 1, p)
    close(ED, up@EU)
    tags = [projector(SD), projector(ED)+projector(EU), projector(SU)]
    close([[np.trace(x@y) for y in tags] for x in tags], np.diag([1, 4, 3]))

    # M - m, with Delta_U = 1. Unused charge blocks have a constant mass.
    sector = np.diag(np.isclose(np.diag(q), 1/3).astype(float))
    mass = np.eye(len(q))-sum(tags)+(np.sqrt(gap2)-1)*(sector-projector(SD)-projector(ED))
    close(mass@ED, 0)
    comm = [mass@o-o@mass for op in ops for o in (op, op.conj().T)]
    W = sum(c.conj().T@c for c in comm)
    close(np.linalg.eigvalsh(W)[-1], cost)
    close(np.trace(W)/2, gap2*(6-2*d)+(10-6*u))

    def column(source, endpoint, x):
        return np.stack([endpoint.conj().T@(op@x-x@op)@source for op in ops])

    observed = np.zeros((3, 3), complex)
    for source, endpoint, strength in [(SD, ED, d), (SU, EU, u)]:
        nspin = source.shape[1]
        matrices = [endpoint.conj().T@op@source for op in ops]
        close(sum(t.conj().T@t for t in matrices), strength*np.eye(nspin))
        close(sum(t@t.conj().T for t in matrices), nspin*strength*np.eye(2)/2)
        cols = np.column_stack([column(source, endpoint, x).ravel() for x in tags])
        observed += cols.conj().T@cols / nspin
    close(observed, np.array(kernel(d, u), dtype=float))

    # Each resolved column has the current spin index and the endpoint spin index.
    Y = [projector(ED[:, i:i+1]) for i in range(2)]
    minus = np.array([1., -1.])/np.sqrt(2)
    plus = np.array([1., 1.])/np.sqrt(2)
    close((Y[0]-Y[1])/np.sqrt(2), np.sqrt(2)*projector(ED)@jz@projector(ED))
    B = np.column_stack([-column(SD, ED, y).ravel() for y in Y])
    close(B, np.sqrt(d/2)*np.eye(4)[:, [0, 3]])
    scalar = column(SD, ED, tags[0]).ravel()
    close(scalar, B@np.ones(2))
    close((B@minus).conj()@scalar, 0)
    # The relative mass vanishes on ED, so its Euclidean propagator is the identity.
    C = B.conj().T@B
    close(C, (d/2)*np.eye(2))
    close(minus@C@minus, d/2)
    close(plus@C@minus, 0)
    # One coherent output, calibrated to agree on the common shift (1,1).
    compressed = np.sqrt(d/2)*plus[None, :]
    C1 = compressed.conj().T@compressed
    close(C1.sum(), C.sum())
    close(minus@C1@minus, 0)
    print("r, p, d, u, W, C--", *(F(x).limit_denominator() for x in
          (gap2, p, d, u, cost, float((minus@C@minus).real))))


if __name__ == "__main__":
    exact()
    models = [Neutral((2, 0), F(8, 3)), Neutral((1, 1), F(5, 3))]
    fock(models, 1, 2/7, 8/7, 4/7, 10/7)
    fock(models, 7/6, 2/7, 8/7, 4/7, 5/3)  # fixed mixture
    fock(models, 7/6, 2/3, 4/3, 4/9, 14/9)
    fock(models, 1, 0, 1, 2/3, 3/2)
