"""Actual marked incidence and flattening over the diagonal and distinct cubic-root charts."""
from functools import cache,reduce
from itertools import combinations

from flint import fmpq_mpoly_ctx

import verify_scalar_quarter_u111_main_nil_pairings as base


def primitive(row,units):
    content = reduce(lambda p,q:p.gcd(q),(q for q in row if q),row[0]*0)
    if not content:
        return row
    den = content*0+1
    for unit in units:
        while not content%unit:
            content /= unit
            den *= unit
    scalar = next(f for f in row if f).leading_coefficient()
    return [f/den/scalar for f in row]


def marked_chart(distinct):
    ring = fmpq_mpoly_ctx.get(('a','b','x','e','u','w')) if distinct else fmpq_mpoly_ctx.get(('a','x','e','u','w'))
    if distinct:
        a,b,x,e,u,w = ring.gens()
    else:
        a,x,e,u,w = ring.gens()
        b = a
    z,o = ring.constant(0),ring.constant(1)
    if distinct:
        den,X,Y = a*b,a*a*b+a*b*b+1,a*a*b*b+a+b
        units = (a,b,a-b,e)
    else:
        den,X,Y = a,a*x,1-a**3+x*a*a
        units = (a,e)
    ca,cb = a*a*den-a*X,b*b*den-b*X
    free = (0,1,2,4,6,9)
    fixed = {10:den,5:-a*den,11:-e*den,8:e*b*den,7:-e*cb,
             3:X*(-a+e*b)-Y*(1-e)+2*e*cb-2*ca}
    matrix = base.matrix()
    def lift(q):
        return sum((t*X**i*Y**j*den**(2-i-j) for (i,j),t in q.to_dict().items()),z)
    orig = [[[lift(q) for q in phase] for phase in row] for row in matrix]
    labels = []
    for mark,other,slope,last in ((2,3,a,ca),(3,2,b,cb)):
        cols = [base.word(mark,i) for i in (0,1,other)]
        word = []
        for j,(q,r,s) in enumerate(zip(*cols)):
            assert q.is_constant() and r.is_constant() and s.is_constant()
            value = (den*(lift(q)+slope*lift(r))+last*lift(s))/den**2
            word.append(-value if j<6 else value)
        for row in orig:
            contracted = [sum((q*b for q,b in zip(col,word)),z) for col in zip(*row)]
            labels.append(primitive([den*contracted[i] for i in free]+[
                sum((contracted[i]*b for i,b in fixed.items()),z)],units))
    targets = ((6,1),(8,0),(10,3),(19,4))+(((18,2),) if distinct else ())
    rows = dict(enumerate(labels))
    pivots = []
    for i,j in targets:
        row = rows.pop(i)
        assert row[j] and primitive([row[j]],units)[0].is_constant()
        pivots.append((j,row))
        for label,s in rows.items():
            if s[j]:
                rows[label] = primitive([row[j]*f-s[j]*q for f,q in zip(s,row)],units)
    assert not any(any(row) for row in rows.values())
    vals = {5:w,6:o}
    if not distinct:
        vals[2] = u
    for j,row in reversed(pivots):
        num = -sum((row[l]*q for l,q in vals.items()),z)
        div = row[j]
        common = num.gcd(div)
        factor = div/common
        vals = {l:q*factor for l,q in vals.items()}
        vals[j] = num/common
    scale = a*a*b if distinct else a
    phase = tuple((scale*vals[free.index(j)])/vals[6] if j in free else scale*fixed[j]/den
                  for j in range(12))
    C = [[sum((t*q for t,q in zip(phase,r)),z) for r in row] for row in orig]
    @cache
    def pf(indices):
        if not indices:
            return o
        return sum(((-1)**(k+1)*C[indices[0]][j]*pf(indices[1:k]+indices[k+1:])
                    for k,j in enumerate(indices[1:],1)),z)
    ss = tuple(range(6))
    return ring,phase,C,pf(ss),[pf(ss+pair) for pair in combinations(range(6,12),2)]
