"""Opus R231: truncated multivariate power series over Q (Fractions), total degree <= D. Own code."""
from fractions import Fraction as Fr


class Ring:
    def __init__(self, n, D):
        self.n, self.D, self.base = n, D, D + 1
        mons = []

        def rec(i, left, cur):
            if i == n:
                mons.append(tuple(cur))
                return
            for e in range(left + 1):
                cur.append(e)
                rec(i + 1, left - e, cur)
                cur.pop()

        rec(0, D, [])
        self.mons = sorted(mons, key=lambda m: (sum(m), tuple(-e for e in m)))
        self.deg = {}
        self.dec = {}
        for m in self.mons:
            c = self.enc(m)
            self.deg[c] = sum(m)
            self.dec[c] = m

    def enc(self, m):
        c, p = 0, 1
        for e in m:
            c += e * p
            p *= self.base
        return c

    # --- constructors
    def const(self, c):
        c = Fr(c)
        return {0: c} if c != 0 else {}

    def var(self, i):
        return {self.base ** i: Fr(1)}

    def lin(self, coeffs, c0=0):
        out = self.const(c0)
        for i, a in enumerate(coeffs):
            a = Fr(a)
            if a != 0:
                out[self.base ** i] = out.get(self.base ** i, Fr(0)) + a
        return {k: v for k, v in out.items() if v != 0}

    # --- arithmetic
    @staticmethod
    def add(a, b):
        out = dict(a)
        for k, v in b.items():
            w = out.get(k, Fr(0)) + v
            if w:
                out[k] = w
            else:
                out.pop(k, None)
        return out

    @staticmethod
    def sub(a, b):
        out = dict(a)
        for k, v in b.items():
            w = out.get(k, Fr(0)) - v
            if w:
                out[k] = w
            else:
                out.pop(k, None)
        return out

    @staticmethod
    def scale(a, c):
        c = Fr(c)
        if c == 0:
            return {}
        return {k: v * c for k, v in a.items()}

    def mul(self, a, b):
        D, deg = self.D, self.deg
        out = {}
        bi = list(b.items())
        for ka, va in a.items():
            da = deg[ka]
            for kb, vb in bi:
                if da + deg[kb] <= D:
                    k = ka + kb
                    out[k] = out.get(k, Fr(0)) + va * vb
        return {k: v for k, v in out.items() if v != 0}

    def inv(self, a):
        a0 = a.get(0, Fr(0))
        assert a0 != 0
        y = self.scale(self.sub(a, {0: a0}), Fr(1) / a0)  # a = a0 (1 + y), y of order >= 1
        out = self.const(1)
        term = self.const(1)
        for _ in range(self.D):
            term = self.scale(self.mul(term, y), -1)
            out = self.add(out, term)
        return self.scale(out, Fr(1) / a0)

    def power(self, a, k):
        out = self.const(1)
        for _ in range(k):
            out = self.mul(out, a)
        return out

    def subst(self, a, i, b):
        """Substitute variable i by series b (b with zero constant term)."""
        assert b.get(0, Fr(0)) == 0
        base_i = self.base ** i
        # group a by exponent of variable i
        groups = {}
        for k, v in a.items():
            e = (k // base_i) % self.base
            rest = k - e * base_i
            groups.setdefault(e, {})[rest] = v
        out = {}
        bp = self.const(1)
        for e in range(max(groups) + 1 if groups else 0):
            if e > 0:
                bp = self.mul(bp, b)
            if e in groups:
                out = self.add(out, self.mul(groups[e], bp))
        return out

    def homog(self, a, d):
        return {k: v for k, v in a.items() if self.deg[k] == d}

    def const_term(self, a):
        return a.get(0, Fr(0))

    def mon_str(self, k):
        return ''.join(str(e) for e in self.dec[k])
