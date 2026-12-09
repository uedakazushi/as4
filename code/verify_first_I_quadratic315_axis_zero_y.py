"""First-form pure-a boundary for y=0, including x=0 and all ordinary ratios."""
from functools import cache, reduce
from itertools import combinations

from flint import fmpq_mpoly_ctx

from first_I_quadratic315_axis_source import AlgebraicCoefficient, axis_source, monic, native, project, strip


def zero_ratio():
    r,free,Q,_,_ = axis_source(True,True)
    assert free == (8,10,11)
    x,y,u,k,c,w,z,h = r.gens()
    unit = (u,u*u-1)
    assert strip(Q[1]*Q[10].derivative(5)-Q[10]*Q[1].derivative(5),unit) == h*h
    zeros = [x,y,u,k,c,w,z,r.constant(0)]
    assert strip(Q[10].compose(*zeros),unit) == w
    zeros[5] = r.constant(0)
    a,b = [Q[i].compose(*zeros) for i in (3,13)]
    assert strip(a*b.derivative(6)-b*a.derivative(6),unit) == 1


def nonzero_ratio():
    R,free,Q,raw_v,_ = axis_source(False,True)
    assert free == (1,10,11)
    B = fmpq_mpoly_ctx.get(('s','k','X','W','Z','H'))
    s,k,X,W,Z,H = B.gens()
    one,zero = B.constant(1),B.constant(0)
    units = [s,s-1,k,k*k-1]
    def descend(f):
        degrees = {(m[2]+m[6])%2 for m in f.monoms()}
        assert len(degrees)==1
        d = degrees.pop()
        return B.from_dict({((m[2]+m[6]-d)//2,m[3],m[0],m[5],m[6],m[7]):c
                            for m,c in f.to_dict().items()})
    q = list(map(descend,Q))
    e = [strip(q[i]*q[1].derivative(3)-q[1]*q[i].derivative(3),units) for i in (0,10)]
    graph = (k*X-(k*k-1)*H)*(k*X+(s-1)*(k*k-1)*H)
    h0,h1 = [monic(f/graph) for f in e]
    assert h0 == s*(k*k+k+1)-k
    assert strip(h0.resultant(h1,0),units) == k**3+3
    heads = [strip(q[i].derivative(3),units) for i in (0,1,10)]
    assert all(all(d<=0 for d in h.degrees()[2:]) for h in heads)
    assert heads[0].resultant(heads[2],0).gcd(heads[1].resultant(heads[2],0)) == 1
    # W=0 on the first graph, and W=k X^2/((s-1)(k²-1)) on the second.
    for count,(hd,wn,wd) in enumerate(((k*k-1,zero,one),(-(s-1)*(k*k-1),k*X*X,(s-1)*(k*k-1)))):
        ph = [project(f,5,k*X,hd) for f in q]
        for i in (0,1,10):
            assert not project(ph[i],3,wn,wd)
        fixed = [strip(project(f,3,wn,wd),units+[X]) for f in ph]
        if count==0:
            assert fixed[6] == 1
        else:
            diff = fixed[6]*fixed[11].derivative(4)-fixed[11]*fixed[6].derivative(4)
            assert strip(diff,units+[X]) == 1

    # At X=0 both graphs give H=W=0. Q4 and the other z-linear equations fix the scalar residues.
    axial = [f.compose(s,k,zero,zero,Z,zero) for f in q]
    residual = [strip(f*axial[3].derivative(4)-axial[3]*f.derivative(4),units) for f in axial if f]
    resultants = [strip(f.resultant(g,0),units) for f,g in combinations(residual,2)
                  if f and g and min(f.degrees()[0],g.degrees()[0])>0]
    gcd = reduce(lambda a,b:a.gcd(b),[f for f in resultants if f])
    plus,minus = k*k+2*k-1,k*k-2*k-1
    assert monic(gcd) == minus*plus**2
    field = AlgebraicCoefficient(B,1,plus)
    val = strip(field.reduce(axial[12]),units)
    field.inverse(val)
    field = AlgebraicCoefficient(B,1,minus)
    fq = [field.reduce(f) for f in axial]
    res = [strip(field.reduce(f*g.derivative(4)-g*f.derivative(4)),units)
           for f,g in combinations(fq,2) if f and g]
    assert reduce(lambda a,b:field.gcd(a,b,0),[f for f in res if f]) == s-2*k-1
    f = field.evaluate(fq[3],0,k*k)
    lead = f.derivative(4)
    assert not field.reduce(-field.inverse(lead)*(f-Z*lead)-(2*k-4))
    for a in (k,-k):
        raw = [field.reduce(v.compose(zero,zero,a,k,zero,zero,a*(2*k-4),zero)) for v in raw_v]
        M = {ij:field.reduce(sum((c.compose(zero,zero,a,k,zero)*x for c,x in zip(row,raw)),zero))
             for ij,row in zip(native.TWELVE,native.kernel())}
        @cache
        def pf(indices):
            if not indices:
                return one
            return field.reduce(sum(((-1)**(m-1)*M[indices[0],indices[m]]*pf(indices[1:m]+indices[m+1:])
                         for m in range(1,len(indices))),zero))
        field.inverse(pf((*range(6),8,10)))

    # At the remaining cubic, h0=0 fixes s. Eliminate W, then Z and X^3.
    coeff = AlgebraicCoefficient(B,1,k**3+3)
    s0 = coeff.reduce(k*coeff.inverse(k*k+k+1))
    rows = [coeff.evaluate(f,0,s0) for f in q]
    for is_zero in (False,True):
        if is_zero:
            source = [f.compose(s,k,zero,W,Z,H) for f in rows]
        else:
            source = []
            for f in rows:
                terms = f.to_dict()
                low = min((m[2]+2*m[3]+m[5] for m in terms),default=0)
                new = {}
                for m,c in terms.items():
                    degree = m[2]+2*m[3]+m[5]-low
                    assert degree%3==0
                    new[0,m[1],degree//3,m[3],m[4],m[5]] = c
                source.append(B.from_dict(new))
        a = source[1]
        v = a.derivative(3)
        val = coeff.reduce(-coeff.inverse(v)*(a-W*v))
        gate = [] if is_zero else [X]
        raw = [strip(coeff.evaluate(f,3,val),gate) for f in source]
        eqs = [f for f in raw if f and f.degrees()[4]<1]
        for a,b in combinations(raw,2):
            if a and b and max(a.degrees()[4],b.degrees()[4])==1:
                f = strip(coeff.reduce(a*b.derivative(4)-b*a.derivative(4)),gate)
                if f and f not in eqs:
                    eqs.append(f)
        axis = 5 if is_zero else 2
        small = sorted(eqs,key=len)[:8]
        projected = [f for f in eqs if not f.degrees()[axis]]
        for a in small:
            for b in eqs:
                if min(a.degrees()[axis],b.degrees()[axis])>0:
                    f = strip(coeff.reduce(a.resultant(b,axis)),gate)
                    if f and f not in projected:
                        projected.append(f)
        if is_zero:
            unit = next(f for f in projected if all(d<=0 for q,d in enumerate(f.degrees()) if q!=1))
            coeff.inverse(unit)
        else:
            gcd = reduce(lambda a,b:coeff.gcd(a,b,5),projected)
            h1 = coeff.reduce(k*coeff.inverse(k*k-1))
            h2 = coeff.reduce(-k*coeff.inverse((s0-1)*(k*k-1)))
            assert gcd == coeff.reduce((H-h1)*(H-h2))


if __name__ == '__main__':
    zero_ratio()
    nonzero_ratio()
    print('PASS first form A=1,C=D=0 and y=0: all scalar residues and the last original eight-Pfaffian excluded')
