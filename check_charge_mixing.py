"""Exact character, orientation and mass checks for charge-mixing.md."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product


def total(weights):
    return tuple(map(sum, zip(*weights)))


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def branching():
    # 2H contains twice the spinor frequencies for the transverse Cartan.
    rows = [(1, *s) for s in product((1, -1), repeat=3)]
    columns = list(zip(*rows))
    for i, u in enumerate(columns):
        for j, v in enumerate(columns):
            assert dot(u, v) == 8 * (i == j)
    weights = [(0,) * 4] + [
        tuple(sign * (i == j) for j in range(4))
        for i in range(4) for sign in (-1, 1)
    ]
    A = Counter(map(total, combinations_with_replacement(weights, 2)))
    A[(0,) * 4] -= 1
    B = Counter(map(total, combinations(weights, 3)))
    S = Counter()
    for s in product((1, -1), repeat=8):
        if s.count(-1) % 2:
            continue
        w = [dot(s, col) for col in columns]
        assert all(t % 4 == 0 for t in w)
        S[tuple(t // 4 for t in w)] += 1
    assert S == A + B
    assert [sum(c.values()) for c in (A, B, S)] == [44, 84, 128]
    assert [sum(w[0]**2 * m for w, m in c.items()) for c in (A, B, S)] == [22, 42, 64]
    print("Spin(9) branching verified on all weights")
    return columns


def orientation(columns):
    # Squared distance in the vector trace, multiplied by four.
    values = Counter()
    for large in range(8):
        for small in combinations([i for i in range(8) if i != large], 3):
            for signs in product((-1, 1), repeat=4):
                z = [0] * 8
                z[large] = 3 * signs[0]
                for i, sign in zip(small, signs[1:]):
                    z[i] = sign
                d4 = 8 * dot(z, z) - sum(dot(z, c)**2 for c in columns)
                values[d4] += 1
    assert sum(values.values()) == 4480
    assert min(values) == 12
    assert values[12] == 64
    print("Minimum squared distance", min(values) // 4, "multiplicity", values[12])
    assert 11 * min(values) == 4 * 33


def charges():
    v = (-1, -1, -1, 3, 0, 0, 0, 0)
    S = Counter(sum(w) for k in range(0, 9, 2) for w in combinations(v, k))
    assert sum(q*q*n for q, n in S.items()) == 384
    assert sum(q**4*n for q, n in S.items()) == 2112
    # Enumerate twice the nonnegative frequencies under the second and fourth traces.
    orbits = [z for parity in (0, 1)
              for z in combinations_with_replacement(range(parity, 7, 2), 8)
              if dot(z, z) == 4 * 12 and sum(a**4 for a in z) == 16 * 84]
    assert orbits == [(0, 0, 0, 0, 2, 2, 2, 6)]
    family = Counter(sum(w) for k in range(6) for w in combinations(v[:5], k))
    assert S == Counter({q: 4 * n for q, n in family.items()})
    three = S - family
    top = three - Counter({2: 6, -2: 6})
    neutral = three - Counter({0: 12})
    for chars, expected, trace in [(top, [12, 18, 12, 6], 240),
                                    (neutral, [0, 18, 18, 6], 288)]:
        assert sum(chars.values()) == 84
        assert [chars[q] for q in range(4)] == expected
        assert all(chars[q] == chars[-q] for q in chars)
        assert sum(q*q*n for q, n in chars.items()) == trace
    print("Top and neutral charge profiles verified")


def family_rules():
    # Colour and weak occupation pairs of exterior monomials.
    Q, U, L, N = (1, 1), (2, 0), (3, 1), (0, 0)
    assert total([Q, U]) == total([L, N])
    table = {}
    for f, n in product((1, -1), repeat=2):
        t = 1
        masses = [(t, t, 3), (t, f, 3), (f, t, 1), (f, n, 1)]
        removed = sum(3 * 4 * colour for a, b, colour in masses if a + b == 0)
        table[f, n] = 96 - removed
    assert table == {(1, 1): 96, (1, -1): 84, (-1, -1): 48, (-1, 1): 36}
    print("Massless states by family orientation", table)


if __name__ == "__main__":
    orientation(branching())
    charges()
    family_rules()
