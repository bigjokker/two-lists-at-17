"""L-Fable R230 (four cases): dense truncated multivariate power series.

Own code, written for this packet. Coefficients live either in Q (fractions.Fraction) or in F_p
(Python ints reduced mod p). A context fixes the number of variables nv and the truncation degree D
(total degree). Series are dense lists indexed by the monomials of degree <= D, ordered by degree,
then lexicographically (descending exponent of the first variable).
"""
from fractions import Fraction


def monomials(nv, D):
    out = []
    def rec(prefix, left, k):
        if k == nv - 1:
            out.append(tuple(prefix + [left]))
            return
        for a in range(left, -1, -1):
            rec(prefix + [a], left - a, k + 1)
    for d in range(D + 1):
        if nv == 0:
            if d == 0:
                out.append(())
            continue
        rec([], d, 0)
    return out


class Ctx:
    """nv variables, truncation at total degree D, coefficient field Q (p=None) or F_p."""

    def __init__(self, nv, D, p=None):
        self.nv, self.D, self.p = nv, D, p
        self.mons = monomials(nv, D)
        self.index = {m: i for i, m in enumerate(self.mons)}
        self.deg = [sum(m) for m in self.mons]
        self.n = len(self.mons)
        self.table = []
        for i, mi in enumerate(self.mons):
            row = []
            for j, mj in enumerate(self.mons):
                if self.deg[i] + self.deg[j] <= D:
                    row.append((j, self.index[tuple(a + b for a, b in zip(mi, mj))]))
            self.table.append(row)
        self.zero_c = Fraction(0) if p is None else 0
        self.one_c = Fraction(1) if p is None else 1

    # coefficient helpers
    def coerce(self, x):
        if self.p is None:
            return Fraction(x)
        if isinstance(x, Fraction):
            if x.denominator % self.p == 0:
                raise ZeroDivisionError('denominator divisible by p: %s' % x)
            return (x.numerator * pow(x.denominator, -1, self.p)) % self.p
        return int(x) % self.p

    def cinv(self, x):
        if self.p is None:
            return 1 / Fraction(x)
        x %= self.p
        if x == 0:
            raise ZeroDivisionError('non-unit mod p')
        return pow(x, -1, self.p)

    def red(self, x):
        return x if self.p is None else x % self.p

    # constructors
    def const(self, a):
        c = [self.zero_c] * self.n
        c[0] = self.coerce(a)
        return Ser(self, c)

    def var(self, i):
        c = [self.zero_c] * self.n
        e = [0] * self.nv
        e[i] = 1
        c[self.index[tuple(e)]] = self.one_c
        return Ser(self, c)

    def zero(self):
        return Ser(self, [self.zero_c] * self.n)


class Ser:
    __slots__ = ('ctx', 'c')

    def __init__(self, ctx, c):
        self.ctx = ctx
        self.c = c

    def copy(self):
        return Ser(self.ctx, list(self.c))

    def __add__(self, o):
        ctx = self.ctx
        if not isinstance(o, Ser):
            o = ctx.const(o)
        return Ser(ctx, [ctx.red(a + b) for a, b in zip(self.c, o.c)])

    __radd__ = __add__

    def __neg__(self):
        ctx = self.ctx
        return Ser(ctx, [ctx.red(-a) for a in self.c])

    def __sub__(self, o):
        if not isinstance(o, Ser):
            o = self.ctx.const(o)
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def scale(self, a):
        ctx = self.ctx
        a = ctx.coerce(a)
        return Ser(ctx, [ctx.red(a * x) for x in self.c])

    def __mul__(self, o):
        ctx = self.ctx
        if not isinstance(o, Ser):
            return self.scale(o)
        out = [ctx.zero_c] * ctx.n
        oc = o.c
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            for j, k in ctx.table[i]:
                b = oc[j]
                if b != 0:
                    out[k] = out[k] + a * b
        if ctx.p is not None:
            p = ctx.p
            out = [x % p for x in out]
        return Ser(ctx, out)

    __rmul__ = __mul__

    def inv(self):
        """1/self for a series whose constant term is a unit."""
        ctx = self.ctx
        a0 = self.c[0]
        ia0 = ctx.cinv(a0)
        # self = a0 (1 + r), r has zero constant term
        r = self.scale(ia0)
        r.c[0] = ctx.zero_c
        out = ctx.const(1)
        term = ctx.const(1)
        for _ in range(ctx.D):
            term = term * (-r)
            out = out + term
        return out.scale(ia0)

    def part(self, d):
        """dict monomial -> coefficient of the homogeneous part of degree d (nonzero only)."""
        ctx = self.ctx
        return {ctx.mons[i]: a for i, a in enumerate(self.c) if ctx.deg[i] == d and a != 0}

    def vec(self, d):
        """coefficient vector of the degree-d part, in the context's monomial order."""
        ctx = self.ctx
        return [a for i, a in enumerate(self.c) if ctx.deg[i] == d]

    def reduce_mod(self, ctxp):
        """map a Q-series to an F_p series (same nv, D); raises if a denominator is divisible by p."""
        assert self.ctx.p is None and ctxp.nv == self.ctx.nv and ctxp.D == self.ctx.D
        return Ser(ctxp, [ctxp.coerce(a) for a in self.c])

    def truncate_to(self, ctx2):
        """same coefficients in a context with smaller D (same nv, same field)."""
        assert ctx2.nv == self.ctx.nv and ctx2.p == self.ctx.p and ctx2.D <= self.ctx.D
        return Ser(ctx2, [a for i, a in enumerate(self.c) if self.ctx.deg[i] <= ctx2.D])


def mons_of_degree(nv, d):
    return [m for m in monomials(nv, d) if sum(m) == d]
