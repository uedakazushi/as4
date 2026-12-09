"""Reduced fractions in QQ(k,tau), using integer FLINT polynomials."""
from flint import fmpz_mpoly_ctx, fmpz_mpoly

PC = fmpz_mpoly_ctx.get(('k', 'tau'))
PZERO, PONE = PC.constant(0), PC.constant(1)
STATS = {'add': 0, 'mul': 0, 'gcd': 0}

def polynomial(value):
    return value if isinstance(value, fmpz_mpoly) else PC.constant(value)

def gcd(a, b):
    STATS['gcd'] += 1
    if a == PONE or a == -PONE or b == PONE or b == -PONE:
        return PONE
    return a.gcd(b)

class RF:
    __slots__ = ('num', 'den')

    def __init__(self, numerator=0, denominator=1, normalize=True):
        n, d = polynomial(numerator), polynomial(denominator)
        assert d, 'zero denominator'
        if not n:
            self.num, self.den = PZERO, PONE
            return
        if normalize and d != PONE and d != -PONE:
            g = gcd(n, d)
            n, d = n // g, d // g
        if d.leading_coefficient() < 0:
            n, d = -n, -d
        self.num, self.den = n, d

    def __bool__(self):
        return bool(self.num)

    def __neg__(self):
        return RF(-self.num, self.den, False)

    def __add__(self, other):
        if not isinstance(other, RF):
            other = RF(other)
        STATS['add'] += 1
        if not self:
            return other
        if not other:
            return self
        a, b, c, d = self.num, self.den, other.num, other.den
        if b == d:
            return RF(a + c, b)
        g = gcd(b, d)
        b1, d1 = b // g, d // g
        n = a * d1 + c * b1
        if not n:
            return RF()
        h = gcd(n, g)
        return RF(n // h, b1 * (d // h), False)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other if isinstance(other, RF) else RF(-other))

    def __mul__(self, other):
        if not isinstance(other, RF):
            other = RF(other)
        STATS['mul'] += 1
        if not self or not other:
            return RF()
        if self.num == self.den:
            return other
        if other.num == other.den:
            return self
        a, b, c, d = self.num, self.den, other.num, other.den
        g1, g2 = gcd(a, d), gcd(c, b)
        return RF((a // g1) * (c // g2), (b // g2) * (d // g1), False)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, RF):
            other = RF(other)
        if not other:
            raise ZeroDivisionError
        return self * RF(other.den, other.num, False)

    def __eq__(self, other):
        if not isinstance(other, RF):
            other = RF(other)
        return self.num * other.den == other.num * self.den

    def complexity(self):
        return len(self.num) + len(self.den)

    def encode(self):
        return [str(self.num), str(self.den)]

    @staticmethod
    def decode(record):
        return RF(fmpz_mpoly(record[0], PC), fmpz_mpoly(record[1], PC), False)

ZERO, ONE = RF(), RF(1)

if __name__ == '__main__':
    import json
    from pathlib import Path
    k, tau = PC.gens()
    cases = [RF(), RF(1), RF(-1), RF(6, 9),
             RF((k-1)*(tau+2), (k-1)*(tau-3)),
             RF(2*(k+1), 3*(tau-2)),
             RF(5*(k-3), 6*(tau-2)),
             RF(k+2, -3*tau), RF(k*k+tau, (k-2)*(tau+3))]
    checks = 0
    for a in cases:
        for b in cases:
            for result, n, d in [
                (a+b, a.num*b.den+b.num*a.den, a.den*b.den),
                (a-b, a.num*b.den-b.num*a.den, a.den*b.den),
                (a*b, a.num*b.num, a.den*b.den)]:
                assert result.num*d == n*result.den
                assert result.den and (not result or gcd(result.num,result.den)==PONE)
                checks += 1
            if b:
                result=a/b
                assert result.num*(a.den*b.num)==(a.num*b.den)*result.den
                assert not result or gcd(result.num,result.den)==PONE
                checks += 1
    assert cases[4] == RF(tau+2,tau-3)
    assert RF(cases[5].num+1,cases[5].den) != cases[5]
    report={'status':'PASS_EXACT_ZZ_PARAMETER_RF_CROSS_PRODUCT_AND_COPRIMALITY_CONTROLS',
            'field':'QQ(k,tau)','checks':checks,'corrupted_numerator_rejected':True,'stats':STATS}
    Path('work/6056_exact_parameter_RF_controls.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
