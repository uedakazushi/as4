"""Exact cubic endpoint exclusions for the length-three planar schemes."""
import json
from itertools import combinations, product
from pathlib import Path

import sympy as sp
from verify_scalar_quarter_onepoint_ex328_single_syzygy import b,c,d,LETTERS,PAIRS,cubic_family


NETS = {'N3':[b*c,c*d,d*d], 'F':[c*c,c*d,d*d], 'C':[c*c,c*d,b*c+d*d]}
SLOTS = {'N3':[(0,1),(1,2)], 'F':[(1,1),(1,2)], 'C':[(0,0),(1,1)]}


def model(name,first,second):
    l,r,a,b,h = cubic_family(NETS[name])
    delta = a-b
    conditions = [delta[i,j]-v for (i,j),v in zip(SLOTS[name],(first,second))]
    gauge = sp.solve(conditions,h,dict=True)[0]
    l,r,a,b = [m.subs(gauge) for m in (l,r,a,b)]
    delta = a-b
    assert not set().union(*(q.free_symbols for q in delta))
    conditions = [f for v in delta.T.nullspace() for f in list(v.T*(l-r))]
    dep = sp.solve(conditions,h,dict=True)
    dep = dep[0] if dep else {}
    l,r,a,b = [m.subs(dep) for m in (l,r,a,b)]
    mat = l.col_join(r)
    e = sp.Symbol('e')
    probes = {'N3':[([1,0,e],2),([0,1,0],1)],
              'F':[([1,e,0],2),([1,0,e],2)],
              'C':[([1,-e**2,e],3)]}
    polys = []
    for point,length in probes[name]:
        jmat = sp.Matrix([[sum(point[p]*(mat[i,PAIRS.index((j,p))]-sp.I*mat[i,PAIRS.index((p,j))])
                               for p in LETTERS) for j in LETTERS] for i in range(6)])
        for rows,cols in product(combinations(range(6),2),combinations(LETTERS,2)):
            minor = sp.expand(jmat[list(rows),list(cols)].det())
            polys.extend(minor.coeff(e,k) for k in range(length))
    rows,cols = list(delta.T.rref()[1]),list(delta.rref()[1])
    missing = [j for j in LETTERS if j not in cols]
    inv = delta.extract(rows,cols).inv()
    piv = inv*(l-r)[rows,:]
    z = sp.symbols('z:'+str(3*len(missing)))
    for i in range(6):
        sym = a[i,:] if i<3 else b[i-3,:]
        coeff = sym[:,cols]
        residual = mat[i,:]-coeff*piv
        scalars = sym-coeff*inv*delta[rows,:]
        for j,pair in enumerate(combinations(LETTERS,2)):
            polys.append(sp.expand(residual[PAIRS.index(pair)]-sum(scalars[col]*z[3*n+j] for n,col in enumerate(missing))))
    out = []
    for q in polys:
        if q and q not in out and -q not in out:
            out.append(q)
    return out,sp.expand((a-sp.I*b).det()),(l,r,a,b,delta)


def main():
    monomials = list(sp.polys.monomials.itermonomials((b,c,d),3))
    for net in ([c*c,b*d,b*c+d*d],[c*d,b*c+d*d,b*d+c*c]):
        products = [sp.Poly(x*q,b,c,d) for x in (b,c,d) for q in net]
        assert sp.Matrix([[q.coeff_monomial(m) for m in monomials] for q in products]).rank()==9
    cert = json.loads((Path(__file__).resolve().parents[1]/'certificates'/'scalar_quarter_onepoint_ex329_length_three.json').read_text())
    for chart,record in cert.items():
        polys,det,_ = model(chart[:-2],int(chart[-2]),int(chart[-1]))
        degree,weights = record
        weights = [sp.sympify(p.replace('^','**'),locals={'ii':sp.I}) for p in weights]
        assert len(weights)==len(polys)
        assert sp.expand(sum(w*f for w,f in zip(weights,polys))-det**degree)==0
    # In the remaining two charts the lift above c² becomes the square c² itself.
    h9,h11 = sp.symbols('h9 h11')
    weights = {18:(1-3*sp.I)/15,19:(1-sp.I)/5,23:(-4-3*sp.I)/15,
               29:(1+12*sp.I)/15,33:(4+3*sp.I)/15,36:(3+7*sp.I)/15,
               40:-1+sp.I/3,44:sp.Rational(8,15),46:(-8+6*sp.I)/15,48:sp.Rational(8,15)}
    for second in (0,1):
        rows,_,(l,r,_,_,delta) = model('C',1,second)
        assert any(q and sp.cancel(q/h9**2).is_number for q in rows)
        assert sp.expand(sum(w*rows[j].subs(h9,0) for j,w in weights.items())-h11)==0
        remaining = (delta.inv()*(l-r))[0,:].subs({h9:0,h11:0})
        assert remaining==sp.Matrix([[int(pair==(1,1)) for pair in PAIRS]])
    print('PASS. On seven length-three charts the tangent determinant vanishes. The other two contain the impossible square c².')


if __name__=='__main__':
    main()
