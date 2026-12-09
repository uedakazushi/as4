"""Exclude opposite exceptional nil ratios on every main U111 projection."""
from functools import cache

from flint import fmpq_mpoly_ctx

from scalar_quarter_u111_positive_phase_graph import base, primitive


def graph(parameters, roots, units, targets):
    ring,a,b,e,w = parameters
    den,X,Y,H,D = roots
    z,o = ring.constant(0),ring.constant(1)
    free = (0,1,2,4,6,9)
    fixed = {10:den,5:-a*den,11:-e*den,8:e*b*den,7:-e*D,
             3:X*(-a+e*b)-Y*(1-e)+2*e*D-2*H}
    def lift(q):
        return sum((t*X**i*Y**j*den**(2-i-j) for (i,j),t in q.to_dict().items()),z)
    flatten = [[[lift(q) for q in col] for col in row] for row in base.matrix()]
    rows = {}
    for mark,other,u,c,sign in ((2,3,a,H,-1),(3,2,b,D,1)):
        cols = [base.word(mark,i) for i in (0,1,other)]
        v = [(den*(lift(q)+u*lift(g))+c*lift(t))/den**2*(sign if j<6 else 1)
             for j,(q,g,t) in enumerate(zip(*cols))]
        for row in flatten:
            contraction = [sum((q*t for q,t in zip(col,v)),z) for col in zip(*row)]
            rows[len(rows)] = primitive([den*contraction[j] for j in free]+[
                sum((t*contraction[j] for j,t in fixed.items()),z)],units)
    pivots = []
    for i,j in targets:
        row = rows.pop(i)
        assert row[j] and primitive([row[j]],units)[0].is_constant()
        pivots.append((j,row))
        for n,r in rows.items():
            if r[j]:
                rows[n] = primitive([row[j]*f-r[j]*g for f,g in zip(r,row)],units)
    def flattenings():
        freevars = [j for j in range(6) if j not in [l for l,r in pivots]]
        assert len(freevars)<=1
        vals = {j:w for j in freevars}
        vals[6] = o
        for j,r in reversed(pivots):
            num = -sum((q*r[l] for l,q in vals.items()),z)
            common = num.gcd(r[j])
            multiplier = r[j]/common
            vals = {l:q*multiplier for l,q in vals.items()}
            vals[j] = num/common
        phase = [den*vals[free.index(j)] if j in free else vals[6]*fixed[j] for j in range(12)]
        m = [[sum((q*t for q,t in zip(col,phase)),z) for col in row] for row in flatten]
        @cache
        def pf(ids):
            if not ids:
                return o
            return sum(((-1)**(j+1)*m[ids[0]][k]*pf(ids[1:j]+ids[j+1:])
                        for j,k in enumerate(ids[1:],1)),z)
        return pf(tuple(range(6))),pf(tuple(range(6))+(7,11))
    return rows,flattenings


def verify():
    ring = fmpq_mpoly_ctx.get(('a','b','h','d','e','w'))
    a,b,h,d,e,w = ring.gens()
    one = ring.constant(1)
    start = ((6,1),(8,0),(10,3))
    def equal_up_to_units(p,q,units):
        assert p and q and primitive([p],units)==primitive([q],units)
    def make(b,h,d,e,units,targets,den=None,X=None,Y=None):
        if den is None:
            den,X,Y = a,a*a-h,1-a*h
            h,d = h*den,d*den
        return graph((ring,a,b,e,w),(den,X,Y,h,d),units,targets)
    rows,_ = make(b,h,d,e,(a,e),start+((21,4),))
    for i in (18,19):
        assert not any(rows[i][:6])
    G = a*a-a*h*b*b-a*h*d+a*b*b*d-2*a*b+a*d*d-h+b*b+d
    equal_up_to_units(rows[18][6],G,(a,e))
    equal_up_to_units(rows[19][6],(a-b)*(a*b*b+h*b+1),(a,e))
    assert G.compose(a,a,h,d,e,w)==(d-h)*(a**3+a*d+1)
    rows,_ = make(a,h,d,e,(a,e),start+((12,2),(19,4)))
    equal_up_to_units(rows[13][6],(e-1)*(a**3+a*d+1),(a,e))
    for D,E in ((-a**3-1,e),(a*h,one)):
        rows,flatten = make(a,a*h,D,E,(a,e),start+((12,2),(19,4)),a,a*a-h,1-a*h)
        assert not any(any(r) for r in rows.values()) and not flatten()[0]
    H = -a*b*b-1
    Gb = sum((f*a**i*b**(j+1-n)*H**n*d**k*e**t*w**l
              for (i,j,n,k,t,l),f in G.to_dict().items()),ring.constant(0))
    assert Gb==(b**3+b*d+1)*(a*a*b+a*d+1)
    for opposite in (False,True):
        B = -a if opposite else b
        den,X,Y = a*B,a*a*B+a*B*B+1,a*a*B*B+a+B
        units = (a,e) if opposite else (a,B,e,a-B,a+B)
        targets = start+(((12,4),(13,5)) if opposite else ((13,4),(15,5),(12,2)))
        for second,D in enumerate((B*B*den-B*X,-a*(B**3+1))):
            rows,flatten = make(B,a*a*den-a*X,D,e,units,targets,den,X,Y)
            P,F = flatten()
            if not second:
                assert not any(any(r) for r in rows.values()) and not P
            elif not opposite:
                assert not any(any(r) for r in rows.values()) and F and P
                equal_up_to_units(P,F,units)
            else:
                assert not any(rows[15][:6])
                equal_up_to_units(rows[15][6],a**6-1,units)
                assert not P%(a**3-1)
                for q in (P,F):
                    assert q%(a**3+1)
                # Compare reductions after identifying a^3=-1, allowing monomial a,e units.
                p,f = P%(a**3+1),F%(a**3+1)
                assert any(primitive([p],units)==primitive([(a**j*f)%(a**3+1)],units)
                           for j in range(3))
    print('PASS: opposite exceptional intrinsic ratios are impossible on every U111 main projection.')


if __name__=='__main__':
    verify()
