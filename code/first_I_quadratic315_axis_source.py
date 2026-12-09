"""Original first-form quadrics at the projective parent (1,0,0,0)."""
from functools import cache, reduce
from hashlib import sha256
import json

from flint import fmpq_mpoly, fmpq_mpoly_ctx

import verify_first_I_gdim306_positive_moving_parent as native


def monic(poly):
    return poly/poly.leading_coefficient() if poly else poly


def strip(poly, units):
    if poly:
        for unit in units:
            while (factor := poly.gcd(unit)) != 1:
                poly = poly/factor
    return monic(poly)


PIVOTS = {
    (False,False): ((0,3),(4,0),(2,2),(1,1),(10,8),(12,5),(8,9),(3,6),(6,11)),
    (False,True): ((0,3),(1,4),(5,0),(2,2),(3,9),(10,8),(12,5),(8,7),(6,6)),
    (True,False): ((0,5),(4,0),(12,3),(8,1),(1,7),(2,2),(3,6),(10,8),(6,9)),
    (True,True): ((0,5),(12,3),(5,0),(8,7),(1,4),(3,9),(11,1),(2,2),(6,6)),
}


@cache
def axis_source(k_zero,y_zero):
    m, beta = native.incidence(native.kernel(),native.frame(),(native.ONE,native.ZERO,native.C,native.ZERO),
                               native.A,(2,3))
    x,y,u,k,c = native.RING.gens()
    substitution = (x,native.ZERO if y_zero else y,u,native.ZERO if k_zero else k,native.ZERO)
    raw = [row+[native.ZERO] for row in m]+[beta+[-native.ONE]]
    old = [[z.compose(*substitution) for z in row] for row in raw]
    pool = dict(enumerate(old))
    units = [u,u-1,u+1]+([] if k_zero else [k,k-1,k+1])+([] if y_zero else [y])
    history = []
    for label,col in PIVOTS[k_zero,y_zero]:
        row = pool.pop(label)
        pivot = row[col]
        assert strip(pivot,units) == 1
        history.append((col,row))
        for pos,other in pool.items():
            if other[col]:
                out = [pivot*a-other[col]*b for a,b in zip(other,row)]
                content = reduce(lambda a,b:a.gcd(b),out,native.ZERO)
                if content:
                    divisor = content/strip(content,units)
                    out = [a/divisor for a in out]
                pool[pos] = out
    assert all(not any(r) for r in pool.values())
    free = [i for i in range(12) if all(i!=j for j,_ in history)]
    ring = fmpq_mpoly_ctx.get(('x','y','u','k','C')+tuple(f'w{i}' for i in free))
    variables = ring.gens()
    def lift(poly):
        return poly.compose(*variables[:5])
    one,zero = ring.constant(1),ring.constant(0)
    v = [zero]*12
    for i,w in zip(free,variables[5:]):
        v[i] = w
    den = one
    for col,row in reversed(history):
        n = -lift(row[-1])*den-sum((lift(q)*w for q,w in zip(row,v)),zero)
        d = lift(row[col])
        common = n.gcd(d)
        n,d = n/common,d/common
        v = [q*d for q in v]
        den = den*d
        v[col] = n
    lifted = list(map(lift,units))
    assert strip(den,lifted) == one
    assert all(not (sum((lift(a)*b for a,b in zip(row,v)),zero)+lift(row[-1])*den) for row in old)
    path = native.ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'
    assert sha256(path.read_bytes()).hexdigest() == '5f49b4214c114ee0818528d42414e42b91f886318cc34151ea223ce5c424f55b'
    data = json.loads(path.read_text())
    texts = data['known_six_quadrics']+[p['quadric'] for p in data['records']]+[data['reflected_quadric']]
    original = fmpq_mpoly_ctx.get(tuple(f'v{i}' for i in range(12))+('x','y','t'))
    X,Y,U = [lift(q) for q in substitution[:3]]
    equations = []
    for text in texts:
        f = fmpq_mpoly(text,original)
        n = f.degrees()[-1]
        output = zero
        for exp,coeff in f.to_dict().items():
            i,j = [i for i,power in enumerate(exp[:12]) for _ in range(power)]
            a,b,d = exp[12:]
            output += coeff*v[i]*v[j]*X**a*Y**b*(U*U+1)**d*U**(n-d)
        equations.append(strip(output,lifted))
    return ring,tuple(free),equations,v,den


def project(poly, axis, numerator, denominator):
    if not poly:
        return poly
    parts = {}
    degree = poly.degrees()[axis]
    for mon,coef in poly.to_dict().items():
        key = list(mon)
        key[axis] = 0
        parts.setdefault(mon[axis],{})[tuple(key)] = coef
    ring = poly.context()
    return sum((ring.from_dict(coeffs)*numerator**i*denominator**(degree-i)
                for i,coeffs in parts.items()),ring.constant(0))


class AlgebraicCoefficient:
    """Arithmetic in a multi-polynomial ring with one number-field coefficient."""
    def __init__(self, ring, index, modulus):
        from flint import fmpq_poly
        self.ring,self.index,self.modulus = ring,index,modulus
        self.gens = ring.gens()
        self.univariate = fmpq_poly
        assert len(modulus.factor()[1]) == 1 and modulus.factor()[1][0][1] == 1

    def reduce(self, f):
        return f % self.modulus

    def inverse(self, f):
        def as_poly(elt):
            assert all(d<=0 for i,d in enumerate(elt.degrees()) if i!=self.index)
            coeffs = [0]*(elt.degrees()[self.index]+1)
            for m,c in elt.to_dict().items():
                coeffs[m[self.index]] = c
            return self.univariate(coeffs)
        g,co,_ = as_poly(self.reduce(f)).xgcd(as_poly(self.modulus))
        assert g == 1
        k = self.gens[self.index]
        return sum((c*k**i for i,c in enumerate(co)),self.ring.constant(0))

    def evaluate(self, f, index, value):
        return self.reduce(project(f,index,value,self.ring.constant(1)))

    def gcd(self, f,g,axis):
        def leading(q):
            d = q.degrees()[axis]
            c = {}
            for m,v in q.to_dict().items():
                if m[axis]==d:
                    n = list(m)
                    n[axis]=0
                    c[tuple(n)]=v
            return self.ring.from_dict(c)
        while g:
            while f and f.degrees()[axis]>=g.degrees()[axis]:
                a = self.reduce(leading(f)*self.inverse(leading(g)))
                f = self.reduce(f-a*self.gens[axis]**(f.degrees()[axis]-g.degrees()[axis])*g)
            f,g = g,f
        return self.reduce(f*self.inverse(leading(f)))
