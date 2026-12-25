"""A rational example and two obstructions from the descent section.
Run with python -I -B reader/examples.py. Only integer arithmetic is used.
"""
from itertools import permutations, combinations

V = range(6)
PAIRS = tuple(combinations(V, 2))


def arithmetic(relation):
    """Return arithmetic in Z[x]/(x^d - sum_j relation[j] x^j).
    Tuples record coefficients of 1,x,...,x^(d-1), in that order.
    """
    d = len(relation)

    def scalar(k):
        return (k,) + (0,) * (d - 1)

    def add(*terms):
        return tuple(sum(row) for row in zip(*terms))

    def mul(a, b):
        c = [0] * (2*d - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i+j] += x*y
        for i in range(2*d-2, d-1, -1):
            for j in range(d):
                c[i-d+j] += c[i]*relation[j]
        return tuple(c[:d])

    return scalar, add, mul


def check(name, relation, den, a, b, matches):
    """a and b are numerator matrices with the same positive denominator."""
    scalar, add, mul = arithmetic(relation)
    zero = scalar(0)

    def lists(m):
        for i in V:
            assert add(*m[i]) == zero
            for j in V:
                assert m[i][j] == m[j][i]
                assert add(*(mul(m[i][k], m[k][j]) for k in V)) == mul(scalar(den), m[i][j])
        assert add(*(m[i][i] for i in V)) == scalar(2*den)
        return (sorted(m[i][i] for i in V),
                sorted(add(m[i][i], m[j][j], m[i][j], m[i][j]) for i, j in PAIRS))

    x, y = lists(a)
    assert (x, y) == lists(b)
    n = sum(all(a[i][j] == b[p[i]][p[j]] for i in V for j in V) for p in permutations(V))
    assert n == matches
    print("%s: both projectors, both lists equal, %d of 720 permutations work" % (name, n))
    return x, y


def rational():
    # The spans of e0-e1,e2-e3 and e1-e2,e3-e4 have visibly different labels.
    def matrix(edges):
        return [[(sum(((i == u)-(i == v))*((j == u)-(j == v)) for u, v in edges),)
                 for j in V] for i in V]
    a = matrix([(0, 1), (2, 3)])
    b = matrix([(1, 2), (3, 4)])
    x, y = check("rational", [0], 2, a, b, 16)
    assert x == [(0,)]*2 + [(1,)]*4
    assert y == [(0,)]*3 + [(1,)]*8 + [(2,)]*4


def pentagon():
    # For z_i = a*zeta^i + b*zeta^(2i), 4 cos(2*pi*k/5) has these coefficients.
    c = [(4, 0), (-1, 1), (-1, -1), (-1, -1), (-1, 1)]
    def project(a, b):
        def entry(i, j):
            if 5 in (i, j):
                return (0, 0)
            return tuple(a*a*c[(i-j)%5][k] + b*b*c[(2*i-2*j)%5][k]
                         + a*b*(c[(i-2*j)%5][k]+c[(2*i-j)%5][k]) for k in range(2))
        return [[entry(i, j) for j in V] for i in V]
    x, y = check("pentagon", [5, 0], 50, project(1, 2), project(2, 1), 0)
    assert x == sorted([(0, 0), (36, 0)] + [(16, 4), (16, -4)]*2)
    assert y == sorted([(36, 0), (14, 6), (14, -6)]
                       + [(16, 4), (16, -4), (34, 10), (34, -10), (34, 2), (34, -2)]*2)
    assert all((x*x-5) % 17 for x in range(17))


def heptagon():
    # c = 2 cos(2*pi/7), c^3 = 1 + 2c - c^2.
    relation = [1, 2, -1]
    scalar, add, mul = arithmetic(relation)
    cos = [(2, 0, 0), (0, 1, 0)]
    for k in range(2, 7):
        cos.append(add(mul(cos[1], cos[-1]), mul(scalar(-1), cos[-2])))

    def project(k):
        def entry(i, j):
            v = add(cos[(i-j)%7], cos[(k*i-k*j)%7],
                    mul(scalar(-1), add(cos[(i-k*j)%7], cos[(k*i-j)%7])))
            assert any(v[1:])
            return v
        return [[entry(i+1, j+1) for j in V] for i in V]

    x, y = check("heptagon", relation, 14, project(2), project(3), 0)
    # List polynomials in descending powers, formed on the numerators.
    for values in (x, y):
        poly = [scalar(1)]
        for t in values:
            poly = [add(u, mul(scalar(-1), mul(t, v))) for u, v in
                    zip(poly + [scalar(0)], [scalar(0)] + poly)]
        assert all(not any(a[1:]) for a in poly)
        if values is x:
            for j, (u, v) in enumerate([(1, 1), (-2, 1), (11, 7), (-30, 49),
                                        (6, 49), (-4, 343), (1, 2401)]):
                assert poly[j][0]*v == u*14**j
    assert all((x**3+x*x-2*x-1) % 17 for x in range(17))
    print("heptagon: both list polynomials have rational coefficients")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required.")
    rational()
    pentagon()
    heptagon()
    print("PASS examples")
