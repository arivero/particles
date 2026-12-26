"""Finite CAR closure, copied-endpoint tests and mass splitting. Python 3, NumPy."""
from collections import Counter
import contextlib
from fractions import Fraction as F
import io
import numpy as np

# The original script runs its checks and prints the full N=2 tables at import.
with contextlib.redirect_stdout(io.StringIO()):
    from check_n2_transitions import Multiplet


def span(*arrays):
    u, s, _ = np.linalg.svd(np.hstack(arrays), full_matrices=False)
    assert not np.any((s > 1e-10) & (s < 1e-7))
    return u[:, s > 1e-8]


def projector(v):
    return v @ v.conj().T


def fraction(x):
    y = F(float(x)).limit_denominator(10000)
    assert abs(x-float(y)) < 1e-9
    return y


def eigenspace(basis, op, value):
    w, u = np.linalg.eigh(basis.conj().T @ op @ basis)
    return basis @ u[:, abs(w-float(value)) < 1e-8]


def spin_content(basis, j2):
    vals = np.linalg.eigvalsh(basis.conj().T @ j2 @ basis)
    counts = Counter(round(np.sqrt(1+4*x)-1) for x in vals)
    assert all(v % (k+1) == 0 for k,v in counts.items())
    return {F(k,2): v//(k+1) for k,v in sorted(counts.items())}


class Neutral:
    def __init__(self, base, r0):
        self.m = m = Multiplet(*base)
        self.eye = np.eye(m.dim)
        self.q = m.I[2]+np.diag((float(r0)-m.grade)/2)
        self.j2 = sum(j@j for j in m.J)
        a,b = self.create = (m.adag[0],m.adag[2])
        self.build = (self.eye, a, b, a@b)
        self.vac = (self.eye-a@a.T)@(self.eye-b@b.T)
        self.sym = (*self.create, *m.J, self.q)

    def branch(self):
        charges = sorted(set(fraction(v) for v in np.diag(self.q).real))
        blocks = {}
        for charge in charges:
            vac = eigenspace(span(self.vac), self.q, charge)
            blocks[charge] = spin_content(vac,self.j2)
        assert sum(4*(2*j+1)*v for row in blocks.values() for j,v in row.items()) == self.m.dim
        return blocks

    def close(self, targets):
        vacuum = span(*(self.vac @ op.T @ targets for op in self.build))
        all_states = span(*(op @ vacuum for op in self.build))
        P = projector(all_states)
        assert np.linalg.norm(P@targets-targets) < 1e-9
        for op in self.sym:
            assert np.linalg.norm(P@op-op@P) < 1e-9
        assert all_states.shape[1] == 4*vacuum.shape[1]
        return P, spin_content(vacuum,self.j2)

    def arrow(self, src, dst, q):
        source = eigenspace(self.m.blocks[src],self.q,q)
        target = eigenspace(self.m.blocks[dst],self.q,q)
        image = span(*(projector(target)@a@source for a in self.create))
        # One spin doublet is reached, even in the repeated antiquark case.
        assert image.shape[1] == 2
        fixed = span(source,image)
        P, spins = self.close(fixed)
        full, _ = self.close(span(source,target))
        n = round(P.trace().real)
        m = round(full.trace().real)
        raising = sum(np.linalg.norm(image.conj().T@a@source)**2 for a in self.create)
        reverse = sum(np.linalg.norm(source.conj().T@a.T@image)**2 for a in self.create)
        assert abs(raising-reverse) < 1e-9
        strength = fraction(raising/source.shape[1])
        back = fraction(reverse/image.shape[1])
        T = projector(fixed)
        leak = fraction(sum(np.linalg.norm(T@a-a@T)**2 for a in self.create))
        assert leak == 2*fixed.shape[1]-2*fraction(raising)
        # A two-mass deformation retaining the original endpoints. Test closure
        # and the full physical algebra with one common normalization.
        mass = 2*P+5*(self.eye-P)
        roots = 2*P+np.sqrt(10)*(self.eye-P)
        assert np.count_nonzero(np.isclose(np.linalg.eigvalsh(mass),2)) == n
        Q = [roots@a for a in self.create]
        for i,A in enumerate(Q):
            for j,B in enumerate(Q):
                assert np.allclose(A@B+B@A,0)
                assert np.allclose(A@B.conj().T+B.conj().T@A, 2*mass*(i==j))
        assert abs(sum(np.linalg.norm(image.conj().T@A@source)**2 for A in Q)
                   -4*raising) < 1e-8
        print(q, 'target',fixed.shape[1], 'closure',n,'all copies',m,
              'spectators', {str(k):v for k,v in spins.items()},
              'forward',strength,'back',back,'leak',leak)
        only, _ = self.close(source)
        print('  source closure', round(only.trace().real),
              'target fraction', fraction(np.linalg.norm(only@image)**2/2))
        return (n,m,strength,back,leak),image,source


def rotations(model, image, source):
    # Repeated antiquarks: eliminate one spectator spin at a time in the
    # upper spin row. Generate the lower spin row with the lowering operator.
    m = model.m
    full = eigenspace(m.blocks[2,1,1], model.q, F(-2,3))
    up = eigenspace(full,m.J[2],.5)
    for j2, overlap, dim in [(0,F(4,5),20),(1,F(1,2),16)]:
        vac = eigenspace(span(model.vac),model.j2,j2*(j2+2)/4)
        P = sum(op@projector(vac)@op.T for op in model.build)
        w,u = np.linalg.eigh(up.conj().T@P@up)
        assert abs(w[0]) < 1e-10 < w[1]
        one = up@u[:, :1]
        new = span(one, (m.J[0]-1j*m.J[1])@one)
        assert fraction(np.linalg.norm(image.conj().T@new)**2/2) == overlap
        low, _ = model.close(span(source,new))
        assert round(low.trace().real) == dim
        print('omit spin', str(F(j2,2)), 'overlap',overlap,'dimension',dim)


def study():
    wanted = {
        ((0,2),2): (11, (16,16,1,F(1,2),4), (12,12,F(2,3),1,6)),
        ((2,0),2): (4, (8,8,1,F(1,2),4), (12,12,F(2,3),1,6)),
        ((1,1),1): (8, (12,24,F(3,2),F(3,4),3), (24,24,F(1,3),F(1,2),8)),
        ((1,1),3): (8, (12,12,F(1,2),F(1,4),5), (8,8,1,F(3,2),4)),
    }
    for base,k in [((0,0),2),((0,2),2),((2,0),2),((1,1),1),((1,1),3)]:
        meson = base==(0,0)
        model = Neutral(base,2 if meson else F(2,3)+k)
        blocks = model.branch()
        print('base 2j,2t, grade', base,k,'Hermitian parameters',
              sum(v**2 for row in blocks.values() for v in row.values()))
        print({str(q):{str(j):v for j,v in row.items()} for q,row in blocks.items()})
        dst = (k+1,1,1)
        if meson:
            assert model.arrow((2,0,2),dst,-1)[0] == (4,4,2,1,2)
            assert model.arrow((2,0,2),dst,0)[0] == (8,8,1,F(1,2),4)
            assert model.arrow((2,2,0),dst,0)[0] == (8,8,1,F(3,2),4)
        else:
            d = model.arrow((k,0,0),dst,F(1,3))
            u = model.arrow((k,2,2),dst,F(-2,3))
            nparams = sum(v**2 for row in blocks.values() for v in row.values())
            assert (nparams,d[0],u[0]) == wanted[base,k]
            if k==1:
                iso_up = model.m.I[0]+1j*model.m.I[1]
                overlap = d[1].conj().T @ iso_up @ u[1]
                assert np.allclose(overlap.conj().T@overlap,np.eye(2))
                rotations(model,u[1],u[2])
                print('overlap squared',fraction(np.linalg.norm(overlap)**2/2))


if __name__ == '__main__':
    study()
