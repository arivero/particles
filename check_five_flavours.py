"""Reproduce five-flavours.md offline with Python 3, NumPy, SciPy and SymPy.

The mass predictions precede the data comparisons. The angle was noticed
after examining the masses. A response basis alone supplies no particle poles.
"""

from itertools import permutations, product
from math import atan2, cos, degrees, pi, sin, sqrt

import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import chi2


def close(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def koide(*q):
    """Arguments are signed amplitudes."""
    return sum(a*a for a in q) / sum(q)**2


def light(r):
    return 13.5 + 4*sqrt(12 - ((1-r)/(1+r))**2)


def root_y(B):
    x = sqrt(B)
    return 2*(x-1) - sqrt(3*(B-4*x+1))


def predict(B):
    """Return all ratios in units of s, checking the original equations."""
    x = sqrt(B)
    S = (2*(1+1/x) + sqrt(3*(1+4/x+1/B)))**2
    d = 1/S
    y = root_y(B)
    c = y*y - 1 - (B-1)*d
    u = d*((108*S+103-16*sqrt(44*S*S+108*S+39))/25)
    angle = degrees(atan2(sqrt(3)*(y+1), 2*x+1-y))
    assert 0 < u < d < 1 < c < y*y < B
    close(koide(1/sqrt(d), 1, 1/x), 2/3)
    close(koide(x, -1, y), 2/3)
    close(1+1.25*(u+d), 4*sqrt(u*d+u+d))
    close(2/(u+d), light(u/d))
    close(y*y, c+(1-d)+B*d)
    return dict(B=B, S=S, d=d, u=u, r=u/d, R=2/(u+d), Y=y*y, c=c,
                bc=B/c, sine=sqrt(d), delta=angle,
                Q=sqrt((1-((u+d)/2)**2)/(d*d-u*u)),
                largest=B/(1+y*y+B), top_b=(1+4*(x+y))**2/B)


def branch():
    allowed = []
    for j in range(3):
        delta = (2*j+1)*pi/15
        q = 1+sqrt(2)*np.cos(delta + 2*pi*np.arange(3)/3)
        close(koide(*q), 2/3)
        if q[0] > q[2]+1e-12 and q[2] > -q[1] > 0:
            allowed.append((delta, q))
    assert len(allowed) == 1
    delta, q = allowed[0]
    close(delta, pi/5)
    close(2*sqrt(2)*(np.prod(q)+.5), (1-sqrt(5))/2)
    B = float((q[0]/q[1])**2)
    p = predict(B)
    close(p['Y'], (q[2]/q[1])**2)
    close(p['delta'], 36)
    assert p['largest'] > 2/3
    # In the mass metric the zero mode does not fix a source normalization.
    m = np.array([p['u'], p['d'], 1.])
    for factor in (1, 2/sqrt(3)):
        columns = np.array([[1., -1., 0.], [-.5, -.5, 1.]]).T
        X = np.diag(np.sqrt(m))@columns@np.diag([1, factor])
        close(X.T@(1/np.sqrt(m)), np.zeros(2))
        if factor == 1:
            G = X.T@X
            close(np.trace(G), 4*sqrt(np.linalg.det(G)))
    a = sqrt(2)*cos(3*delta)
    print("Signed (b, s, C) roots", q)
    print("Fixed phase", p)
    print("Two-copy source ratio", (1-a)/(1+a))
    cd, cb = abs(ckm(p['sine'])[1, [0, 2]])**2
    shift = (B-1)*(cd-p['d'])-(1-p['d'])*cb
    close(p['c']-shift, 11.7745231032)
    print("CKM shift, c/s with other mixing inputs restored", shift, p['c']-shift)
    return B


def ckm(s12=.22517, s23=.04189, s13=.003763, phase=1.154):
    """PDG 2026, eq. (12.28), Dirac phase in radians."""
    i, j, k = np.sqrt(1-np.array([s12, s23, s13])**2)
    a = np.exp(1j*phase)
    W = np.array([[i*k, s12*k, s13/a],
                  [-s12*j-i*s23*s13*a, i*j-s12*s23*s13*a, s23*k]])
    close(W@W.conj().T, np.eye(2))
    return W


def reflected(B, c, down, strange, *angles):
    p, q = abs(ckm(*angles)[1, [0, 2]])**2
    Y = c+1+(B-1)*p-(1-down/strange)*q
    return np.array([Y, koide(-1, sqrt(Y), sqrt(B))])


def sources():
    W = ckm()
    p, q = abs(W[1, [0, 2]])**2
    print("cd, cb weights and ratio", p, q, p/q)
    B, c, d = 53.88, 11.761, 4.70/92.9
    U, D = np.diag([2.16/92.9, c]), np.diag([d, 1, B])
    target = root_y(B)**2
    bound = c+1+(B-1)*sum(abs(W[:, 2])**2)
    assert bound < target
    print("Target, minimum b weight, ordinary upper bound",
          target, (target-c-1)/(B-1), bound)
    print("Unmixed and minimum K", koide(-1, sqrt(c+1), sqrt(B)),
          (c+2)/(2*(c+2-sqrt(c+1))))
    for label, F in [('ordinary', W), ('exchanged', W[:, ::-1])]:
        H = U + F@D@F.conj().T
        Y = H[1, 1].real
        A = U@F+F@D
        close(A@F.conj().T, H)
        n = np.linalg.svd(F, full_matrices=True)[2][-1].conj()
        close(F@n, np.zeros(2))
        v = F@D@n
        close(A@A.conj().T-H@H, np.outer(v, v.conj()))
        K = koide(-1, sqrt(Y), sqrt(B))
        print(label, "Y, K, eigenvalues", Y, K, np.linalg.eigvalsh(H))
        if label == 'exchanged':
            close([Y, K], reflected(B, c, 4.70, 92.9))
            close(K, .6667732491538523)
    # Independent-error illustration only. Use upper CKM errors when asymmetric.
    x = np.array([B, c, 4.70, 92.9, .22517, .04189, .003763, 1.154])
    err = [.12, .047/1.645, .07/1.645, .7/1.645, .00068, .00081, .000088, .025]
    shifts = np.array([(reflected(*(x+h))-reflected(*(x-h)))*50
                       for h in np.diag(err)/100])
    sigma = np.linalg.norm(shifts, axis=0)
    print("Illustrative errors in Y and K", sigma)
    close(sigma[1], .00023365705)
    print("Full CKM c/s if the signed triple is exact", c+target-Y)
    print("Two-family shift in Y at fixed d/s and c/s", c+1+(B-1)*d-Y)

    # Mixed listings, then Huang & Zhou Table 2, Full SM at M_Z, in MeV.
    b, s, c = 4186., 92.9, 1272.9
    print("Mixed: K(c+s), K(t,b,c+s), implied t/GeV",
          koide(-sqrt(s), sqrt(c+s), sqrt(b)),
          koide(sqrt(172600), sqrt(b), sqrt(c+s)),
          predict(b/s)['top_b']*b/1000)
    b, s, c, d, t = 2839., 53.16, 620., 2.67, 168260.
    Y, K = reflected(b/s, c/s, d, s)
    print("M_Z: required and actual t/b, signed and positive K",
          predict(b/s)['top_b'], t/b, K, koide(sqrt(t), sqrt(b), sqrt(s*Y)))


def alternatives():
    """Earlier formulae transplanted into the present scale convention."""
    def from_S(S):
        x = sqrt(S)
        return (2*(1+x)-sqrt(3*(1+4*x+S)))**-2

    k = 2+sqrt(3)
    L0 = np.array([[0, 1, -1], [1, -1, 0], [1, -1, 0]])
    L = L0.T@L0
    rows = np.array([[1, 0, 0], [0, 1/sqrt(2), 1/sqrt(2)]])
    for J in [2, 12]:
        CJ = np.array([[0, sqrt(J)], [sqrt(J), -J]])
        vals = abs(np.linalg.eigvalsh(CJ))
        close(koide(0, *vals), (J+2)/(J+4))
        if J == 2:
            close(rows@L0@L0.T@rows.T, 2*np.eye(2)-CJ)
        else:
            close(koide(0, *np.sqrt(vals)), 2/3)
    close(np.linalg.eigvalsh(L@L), [0, 6/k, 6*k])
    A = 4*np.eye(3)-L
    close(np.linalg.eigvalsh(A@A), [2/k, 2*k, 16])
    close(koide(-1, k, sqrt(8*k)), 2/3)
    close(8*k/(1+k*k+8*k), 2/3)
    close(root_y(8*k), k)
    print("Double root", 8*k)
    print("Brilliant, sin(theta)=2/9, theta=2/9",
          from_S(10+4*sqrt(6)), from_S(81/4), from_S(1/sin(2/9)**2))
    def down_angle(b):
        root = sqrt(predict(b)['d'])
        return atan2(sqrt(3)*(1-root), 2*sqrt(b)-1-root)

    porter = brentq(lambda b: down_angle(b)-1/9, 38, 53)
    print("Direct positive down-root angle 1/9", porter)
    close(porter, 44.23807975)
    print("Tangent convention sine", 1/sqrt(1+predict(53.88)['S']))
    literal = brentq(lambda b: sqrt(b)-3-sqrt(predict(b)['c']), 35, 60)
    common = (3+(1+3*sqrt(5))/2)**2
    close(sqrt(common), 3+root_y(common))
    print("R2 with c, with C, old two-rule value", literal, common, (5+sqrt(3))**2)
    r = 4/9
    B = from_S((1+r)*light(r)/2)
    close(predict(B)['r'], r)
    print("r=4/9", B)


def statistics(B):
    # A. Bazavov et al. arXiv:1802.04248, Table IV. No absolute charm mass.
    obs = np.array([4.578, .08487, .004291, .001955])
    err = np.array([.008, .00018, .000039, .000037])
    corr = np.array([[1, .45502225, .04855992, .23627864],
                     [.45502225, 1, .43609054, .47252309],
                     [.04855992, .43609054, 1, -.32724921],
                     [.23627864, .47252309, -.32724921, 1]])
    L = np.linalg.cholesky(corr)

    def ratios(b):
        p = predict(b)
        return np.array([b, 1, p['d'], p['u']])/p['c']

    def cost(b):
        y = np.linalg.solve(L, (ratios(b)-obs)/err)
        return y@y

    print("Predicted (b,s,d,u)/c", ratios(B))
    print("Marginal pulls", (ratios(B)-obs)/err)
    print("Fixed chi2, chi2/4, nominal p", cost(B), cost(B)/4, chi2.sf(cost(B), 4))
    fit = minimize_scalar(cost, bounds=(35, 65), method="bounded",
                          options={"xatol": 1.e-12})
    assert fit.success
    lo = brentq(lambda b: cost(b)-fit.fun-1, 45, fit.x)
    hi = brentq(lambda b: cost(b)-fit.fun-1, fit.x, 60)
    print("Free chi2, nominal p (3 dof), delta chi2",
          fit.fun, chi2.sf(fit.fun, 3), cost(B)-fit.fun)
    print("Profile B at delta chi2=1", lo, fit.x, hi)
    print("Profile in degrees", *[predict(b)['delta'] for b in (hi, fit.x, lo)])
    close(cost(B), 3.01882335006)
    close(fit.fun, 3.0051626416, 1e-8)


def reflection(i, j):
    """Double commutator on the five diagonal coefficients."""
    eye = np.eye(5, dtype=int)
    E = np.outer(eye[i], eye[j])

    def act(x):
        X = np.diag(x)
        Y = E.T@X-X@E.T
        return np.diag(X-E@Y+Y@E)

    S = np.stack([act(e) for e in eye], axis=1)
    assert np.array_equal(S, eye-np.outer(eye[i]-eye[j], eye[i]-eye[j]))
    return S


def trees():
    # 0=u, 1=c, 2=d, 3=s, 4=b. All spanning trees of K_{2,3} in all orders.
    edges = list(product(range(2), range(2, 5)))
    eye = np.eye(5, dtype=int)
    n = 0
    for order in permutations(edges, 4):
        vertices = {0}
        for _ in range(4):
            for i, j in order:
                if i in vertices or j in vertices:
                    vertices |= {i, j}
        if len(vertices) != 5:
            continue
        n += 1
        P = eye.copy()
        for i, j in order:
            P = P@reflection(i, j)
        assert np.array_equal(np.linalg.matrix_power(P, 5), eye)
        total = sum(np.linalg.matrix_power(P, j) for j in range(5))
        assert np.array_equal(total, np.ones_like(P))
    assert n == 288
    print("Trees, ordered products checked", n//24, n)
    P = reflection(4, 0)@reflection(0, 3)@reflection(3, 1)@reflection(1, 2)
    # Alternatively attach the spectator to a four-flavour tree via d <-> b.
    P4 = reflection(2, 0)@reflection(0, 3)@reflection(3, 1)
    P5 = reflection(2, 4)@P4
    close(np.linalg.matrix_power(P4, 4), eye)
    close(sum(np.linalg.matrix_power(P5, j) for j in range(5)), np.ones_like(P5))
    charge = np.diag([2, 2, -1, -1, -1])
    assert np.any(P@charge != charge@P)
    return P


def current_control():
    """The canonical involutions of the full currents give a different result."""
    def swap(W):
        h = W.conj().T
        return np.block([[np.zeros((2, 2)), W], [h, np.eye(3)-h@W]])

    R = np.eye(3)[[2, 1, 0]]
    for angle in [0., .227, .85, 1.3]:
        W = ckm(sin(angle), 0, 0)
        S = swap(W)
        close(S@S, np.eye(5))
        A = S@swap(W@R)
        close(np.linalg.matrix_power(A, 3), np.eye(5))
        close(np.trace(A), 2.)
        assert np.linalg.matrix_rank(A-np.eye(5), tol=1e-10) == 2
    print("Two Cabibbo current involutions give order three")


def cartan(P):
    I = np.eye(5)
    L = I-np.ones((5, 5))/5
    R = np.stack([np.outer(x, x).reshape(-1) for x in L], axis=1)
    gram = R.T@R
    close(gram, 3*I/5+np.ones((5, 5))/25)
    close(np.linalg.eigvalsh(gram), [.6]*4+[.8])
    embed = R@(L/sqrt(.6)+(I-L)/sqrt(.8))
    close(embed.T@embed, I)
    close(embed.T@np.kron(P, P)@embed, P)
    print("Response Gram eigenvalues", np.linalg.eigvalsh(gram))
    w = sp.symbols("w")
    phi = (sp.eye(5)+w*sp.Matrix(P)).det()
    assert sp.expand(phi-1-w**5) == 0
    red = sp.cancel(phi/(1+w))
    assert sp.simplify(red/w**2-((w+1/w)**2-(w+1/w)-1)) == 0
    print("Full and traceless determinants", phi, red)

    def character(a):
        return int(np.trace(np.linalg.matrix_power(P, a)))-1

    for j in range(5):
        chi2sym = (character(j)**2+character(2*j))//2
        assert chi2sym == (10 if j == 0 else 0)


def lift(P):
    S = np.roll(np.eye(3), 1, axis=0)
    U = np.kron(S, P)
    omega = np.exp(2j*pi/5)
    phases = np.zeros(5, complex)
    e = np.eye(5)[:, 0]
    for j in range(5):
        phases[np.argmax(e)] = omega**j
        e = P@e
    D = np.diag(phases)
    close(D@P@D.conj().T, omega*P)
    V = np.kron(np.eye(3), D)
    I = np.eye(15)

    def Q(x):
        return I+(np.exp(1j*x)*U+np.exp(-1j*x)*U.T)/sqrt(2)

    for k in range(1, 16):
        close(np.trace(np.linalg.matrix_power(U, k)), 15 if k == 15 else 0)
    for delta in [pi/5, pi/12, .371, 1.412, 0]:
        z = np.exp(1j*delta)
        close(V@Q(delta)@V.conj().T, Q(delta+2*pi/5))
        close(np.linalg.det(I+z*U), 1+z**15)
        q = 1+sqrt(2)*np.cos(delta+2*pi*np.arange(15)/15)
        close(np.linalg.eigvalsh(Q(delta)), np.sort(q))
        close(sum(q**4), 15*17/2)
        q0 = q[::5]
        close(sum(q**4)-sum(q0**4), 102-6*sqrt(2)*cos(3*delta))
        W = z**3*np.linalg.matrix_power(P, 3)
        F = -.5*np.eye(5)+(W+W.conj().T)/(2*sqrt(2))
        close(np.trace(np.linalg.matrix_power(F, 6))/5,
              41/64-3*sqrt(2)/128*cos(15*delta))
        close(np.trace(np.linalg.matrix_power(F, 12))/5,
              93109/65536-11583*sqrt(2)/32768*cos(15*delta)+9/8192*cos(30*delta))
        close(np.prod(q0), -.5+cos(3*delta)/sqrt(2))
    sectors = 1+sqrt(2)*np.cos(pi/5 + 2*pi*np.arange(5)[:, None]/5 + 2*pi*np.arange(3)/3)
    close(np.sort(sectors[0]), np.sort(sectors[4]))
    _, counts = np.unique(sectors.round(10), return_counts=True)
    assert sorted(counts) == [1]+[2]*7
    print("Covariance, spectrum, traces and singlet subtraction verified")
    delta = pi/5
    f = -.5+cos(3*delta)/sqrt(2)
    print("Unprojected slope", -18*f**5*sin(3*delta)/sqrt(2))
    t = sp.symbols('t')
    for p in (2, 4, 6, 12):
        poly = sp.expand((-sp.Rational(1, 2)+(t+1/t)*sp.sqrt(2)/4)**p)
        coefficients = {3*m: (2 if m else 1)*poly.coeff(t, m)
                        for m in range(0, p+1, 5)}
        curvature = sum(k**2*float(a)*cos(k*delta) for k, a in coefficients.items())
        assert (curvature > 0) == (p >= 6)
        print("Power, surviving cosines, curvature with minus sign", p, coefficients, curvature)


def loops(p):
    """Exact Fourier bound in Q(sqrt(2)), including the infinite tail."""
    t = sp.symbols("t")
    poly = sp.expand((1+(t+t**-1)/sp.sqrt(2))**p)
    a = {i: poly.coeff(t, i) for i in range(-p, p+1)}
    alpha = 3*sp.pi/4
    for j in range(p):
        for trig in [sp.cos, sp.sin]:
            moment = sum(ak*k**j*trig(alpha*k) for k, ak in a.items())
            assert sp.expand(moment) == 0

    def coeff(n):
        assert n > p
        return sp.expand(-4*sum(ak*sp.cos(alpha*(n-k))/(n-k) for k, ak in a.items()))

    c = coeff(15)
    target = {4: 277*sp.sqrt(2)/2771340, 8: -5693*sp.sqrt(2)/2677114440}
    assert sp.simplify(c-target[p]) == 0
    A = sum(abs(k)**p*ak for k, ak in a.items())
    M = 5
    R = sum(m*m*abs(coeff(15*m)) for m in range(2, M+1))
    T = 4*A/(15**(p+1)*(1-sp.Rational(p, 15*(M+1))))/((p-2)*M**(p-2))
    bound = {4: sp.Rational(657, 10**7), 8: sp.Rational(875, 10**10)}[p]
    assert bool(R+T < bound) and bool(bound < abs(c))
    print("p, c15, numerical c15, A_p, weighted tail bound", p, c, float(c), A, float(R+T))

    # Independent quadrature over one period, outside the proof.
    def g(theta):
        q = 1+sqrt(2)*np.cos(theta)
        return q**p*np.log(np.maximum(q*q, 1e-300))

    theta = 2*pi*np.arange(32768)/32768
    close(2*np.mean(g(theta)*np.cos(15*theta)), float(c), tol=5e-11)

    def angular(x):
        return (1 if p == 4 else -2)*sum(g(x+2*pi*np.arange(15)/15))

    assert angular(pi/5) < angular(0)
    print("V(0)-V(pi/5) without dimensionful prefactor", angular(0)-angular(pi/5))


def main():
    B = branch()
    for b in (53.76, 53.88, 54.00):
        print("Varying PDG b/s only", predict(b))
    sources()
    alternatives()
    statistics(B)
    P = trees()
    current_control()
    cartan(P)
    lift(P)
    for power in (4, 8):
        loops(power)


if __name__ == "__main__":
    main()
