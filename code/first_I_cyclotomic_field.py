"""Exact Q(omega)(tau) arithmetic and ordinary homogeneous division.

omega^2+omega+1=0. No degree-four Groebner confluence is assumed.
"""
from functools import lru_cache
import itertools
import math
from flint import fmpz_poly, fmpz_mpoly_ctx, fmpz_mpoly, fmpq_mpoly_ctx, fmpq_mpoly

PZERO, PONE = fmpz_poly([]), fmpz_poly([1])
PARAMETERS = fmpz_mpoly_ctx.get(('k', 'tau'))
W_PARAMETERS = fmpq_mpoly_ctx.get(tuple('w'+str(i) for i in range(9))+('k', 'tau'))


def common_divisor(u, v, d):
    # A divisor of a constant integer polynomial is constant. Taking contents
    # is exactly gcd(u,v,d), without an unnecessary polynomial gcd of u and v.
    if d.degree() == 0:
        return fmpz_poly([math.gcd(int(u.content()), int(v.content()), int(d[0]))])
    return u.gcd(v).gcd(d)

class CF:
    """(u(tau)+omega*v(tau))/d(tau), with integer polynomials."""
    __slots__ = ('u', 'v', 'd')

    def __init__(self, u=PZERO, v=PZERO, d=PONE, normalized=False):
        assert d, 'zero field denominator'
        if not u and not v:
            u, v, d = PZERO, PZERO, PONE
        elif not normalized:
            g = common_divisor(u, v, d)
            u, v, d = u//g, v//g, d//g
            if d.leading_coefficient() < 0:
                u, v, d = -u, -v, -d
        self.u, self.v, self.d = u, v, d

    def __bool__(self):
        return bool(self.u or self.v)

    def __neg__(self):
        return CF(-self.u, -self.v, self.d, True)

    def __add__(a, b):
        if not a:
            return b
        if not b:
            return a
        g = a.d.gcd(b.d)
        d1, d2 = a.d//g, b.d//g
        u, v = a.u*d2+b.u*d1, a.v*d2+b.v*d1
        h = common_divisor(u, v, g)
        return CF(u//h, v//h, a.d*d2//h, True)

    def __sub__(a, b):
        return a+(-b)

    def __mul__(a, b):
        if not a or not b:
            return ZERO
        g, h = common_divisor(a.u, a.v, b.d), common_divisor(b.u, b.v, a.d)
        au, av, bd = a.u//g, a.v//g, b.d//g
        bu, bv, ad = b.u//h, b.v//h, a.d//h
        s = av*bv
        return CF(au*bu-s, au*bv+av*bu-s, ad*bd)

    def inverse(a):
        assert a, 'inverse of zero'
        return CF((a.u-a.v)*a.d, -a.v*a.d, a.u*a.u-a.u*a.v+a.v*a.v)

    def __eq__(a, b):
        return a.u*b.d == b.u*a.d and a.v*b.d == b.v*a.d

    def encode(self):
        return [[int(c) for c in p] for p in (self.u, self.v, self.d)]

    @staticmethod
    def decode(data):
        assert len(data) == 3
        return CF(*(fmpz_poly(p) for p in data))

ZERO, ONE = CF(), CF(PONE)


def fold(text):
    """Specialize an integer k,tau polynomial modulo k^2+k+1."""
    groups = [{}, {}]
    for (a, b), c in fmpz_mpoly(text, PARAMETERS).to_dict().items():
        entries = [(0, 1)] if a % 3 == 0 else [(1, 1)] if a % 3 == 1 else [(0, -1), (1, -1)]
        for j, sign in entries:
            groups[j][b] = groups[j].get(b, 0)+int(c)*sign
    return CF(*(fmpz_poly([row.get(i, 0) for i in range(max(row, default=-1)+1)])
                for row in groups))


def decode_fraction(data):
    assert len(data) == 2
    return fold(data[0])*fold(data[1]).inverse()


def parse_w(text):
    groups = {}
    for e, c in fmpq_mpoly(text, W_PARAMETERS).to_dict().items():
        monomial = e[:9]
        numerator = fmpz_poly([0]*e[10]+[int(c.numerator)])
        denominator = fmpz_poly([int(c.denominator)])
        for j, sign in ([(0, 1)] if e[9] % 3 == 0 else [(1, 1)] if e[9] % 3 == 1 else [(0, -1), (1, -1)]):
            coefficient = CF(sign*numerator if j == 0 else PZERO,
                             sign*numerator if j == 1 else PZERO, denominator)
            groups[monomial] = groups.get(monomial, ZERO)+coefficient
    return {m: c for m, c in groups.items() if c}


class Division:
    def __init__(self, candidate):
        self.priority = candidate['variable_priority']
        assert self.priority == [7, 1, 5, 8, 6, 2, 4, 0, 3]
        self.G, self.LM = [], []
        for encoded in candidate['generators']:
            raw = {tuple(m): fold(text) for m, text in encoded}
            lm = max(raw, key=self.key)
            assert raw[lm], 'leading coefficient vanishes on cyclotomic curve'
            inverse = raw[lm].inverse()
            g = {m: c*inverse for m, c in raw.items() if c}
            assert g[lm] == ONE
            assert all(g[m]*raw[lm] == raw[m] for m in g)
            self.G.append(g)
            self.LM.append(lm)
        assert [sum(m) for m in self.LM] == [2]*15+[3]*22+[4]*4
        self.monomials, self.rules = {}, {}
        for degree in (2, 3, 4):
            self.monomials[degree] = sorted(
                (tuple(ix.count(j) for j in range(9))
                 for ix in itertools.combinations_with_replacement(range(9), degree)),
                key=self.key, reverse=True)
            for m in self.monomials[degree]:
                for lm, g in zip(self.LM, self.G):
                    if self.divides(lm, m):
                        shift = self.sub(m, lm)
                        self.rules[m] = [(self.add(e, shift), -c) for e, c in g.items() if e != lm]
                        break
        self.reductions = 0

    @lru_cache(None)
    def key(self, m):
        return sum(m), tuple(-m[j] for j in reversed(self.priority))

    @staticmethod
    def divides(a, b):
        return all(x <= y for x, y in zip(a, b))

    @staticmethod
    def add(a, b):
        return tuple(x+y for x, y in zip(a, b))

    @staticmethod
    def sub(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def reduce(self, f):
        f = {m: c for m, c in f.items() if c}
        if not f:
            return {}
        degrees = {sum(m) for m in f}
        assert len(degrees) == 1
        degree = next(iter(degrees))
        remainder = {}
        for m in self.monomials[degree]:
            c = f.pop(m, ZERO)
            if not c:
                continue
            if m not in self.rules:
                remainder[m] = c
                continue
            for ex, co in self.rules[m]:
                f[ex] = f.get(ex, ZERO)+c*co
            self.reductions += 1
        assert not f
        return remainder

    def spair(self, i, j):
        lcm = tuple(max(a, b) for a, b in zip(self.LM[i], self.LM[j]))
        f = {self.add(m, self.sub(lcm, self.LM[i])): c for m, c in self.G[i].items()}
        for m, c in self.G[j].items():
            ex = self.add(m, self.sub(lcm, self.LM[j]))
            f[ex] = f.get(ex, ZERO)-c
        return f
