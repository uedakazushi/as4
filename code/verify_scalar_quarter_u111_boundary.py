"""Exact polynomial row certificates and closed-fiber Hilbert tests for the U111 boundary."""
from pathlib import Path
import json

import sympy as S
from flint import fmpq

from scalar_quarter_fixed_projection_kernel import Y, reconstruct
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from verify_scalar_quarter_rank_drop_transverse_nets import degree_four,membership,relations,v,h

a,b,c,d = Y
n = S.Symbol("n",real=True)
U = [a*c,a*d,b*c-a*a,c*c-a*b,c*d]
path = Path(__file__).resolve().parents[1]/"certificates/scalar_quarter_u111_boundary_linear_units.json"


def open_chart():
    raw = reconstruct_unit_kernel(U+[b*d+a*a+n*c*c],(n,),())
    basis = S.eye(12)
    rules = [[(9,)],[(4,6),(5,-6),(7,),(10,)],[(0,),(2,),(3,),(5,),(6,)]]
    witness = json.loads(path.read_text())
    assert len(rules)==len(witness)
    for chart,identities in zip(rules,witness):
        native = native_pfaffians(raw["kernel"]*basis,(n,))
        polys = [f for _,f in native["sources"]]
        ctx = native["context"]
        vs = ctx.gens()[:-1]
        par = ctx.gens()[-1]
        L = S.zeros(len(chart),len(vs))
        assert len(identities)==len(chart)
        for i,(terms,identity) in enumerate(zip(chart,identities)):
            for j in terms:
                L[i,abs(j)]=1 if j>=0 else -1
            target = native["SS"]*sum((int(co)*x for co,x in zip(L.row(i),vs)),ctx.constant(0))
            lhs = ctx.constant(0)
            target_coefficient = ctx.constant(0)
            for number,power,c0 in identity:
                coefficient = fmpq(c0)*par**power
                if number==-1:
                    target_coefficient += coefficient
                    lhs += coefficient*target
                else:
                    assert 0<=number<len(polys)
                    lhs += coefficient*polys[number]
            assert not lhs and target_coefficient in (ctx.constant(1),par)
        basis = basis*S.Matrix.hstack(*L.nullspace())
    terminal = native_pfaffians(raw["kernel"]*basis,(n,))
    ctx = terminal["context"]
    r0,r1,par = ctx.gens()
    assert terminal["SS"]==-8*r0**3
    nonzero=[pol for _,pol in terminal["sources"] if pol]
    divisor = nonzero[0]
    for pol in nonzero[1:]:
        divisor = divisor.gcd(pol)
    assert divisor==r0*r0+4*r1*r1
    # Two displayed factors have no common projective root off that quadric at any n!=0.
    quotients = [pol//divisor for pol in nonzero]
    # Use both rational-function free native quadrics and the n-scaled ones.
    rr = S.symbols("x0 x1")
    uni = []
    for pol in quotients:
        dct = pol.to_dict()
        exponents = {m[2] for m in dct}
        if len(exponents)==1:
            uni.append(S.Poly(sum(S.Rational(str(co))*rr[1]**m[1] for m,co in dct.items()),rr[1]))
    gcd = uni[0]
    for poly in uni[1:]:
        gcd = gcd.gcd(poly)
    assert gcd.degree()==0
    for e in [S.I,-S.I]:
        phases = {1:1,4:-e/2,5:e/2,6:e/2}
        degree_four(relations(raw,phases),n,37)


def axes():
    raw = reconstruct(U+[b*d+a*a],bordered=False)
    A,B,L,N,D = v[3],v[7],v[8],v[10],v[11]
    membership(raw,[v[9],2*v[6]-B,v[5]+N,v[4],v[2]+2*L,2*v[1]+B-2*D,v[0]-2*N,
                    (B-2*D)*N,L**2+(A-2*D)*N,(B-2*D)*L,(B-2*D)*(A+B),
                    (A**2+4*D**2)*N,(A**2+4*D**2)*L,(B-2*D)*(B**2+4*D**2),
                    (A+2*D)*(A**2+4*D**2),h*D*((2*B**2-8*B*D+8*D**2)-4*A*D)+1])
    def model(a0,b0,val):
        a0,b0,val = map(S.sympify,(a0,b0,val))
        m = val**2/(2-a0)
        return relations(raw,{0:2*m,1:1-b0/2,2:-2*val,3:a0,5:-m,6:b0/2,7:b0,8:val,10:m,11:1})
    for e in (2*S.I,-2*S.I):
        degree_four(model(e,-e,0),n,37)
        degree_four(model(e,2,n),n,37)
    R = model(-2,2,0)
    from verify_scalar_quarter_rank_drop_transverse_nets import word_matrix
    I = S.I
    expected = [
        {"ac":(1-I)/2,"ca":(1+I)/2},{"ad":(1-I)/2,"da":(1+I)/2},
        {"aa":-1,"bc":(1+I)/2,"cb":(1-I)/2},{"ab":-(1+I)/2,"ba":-(1-I)/2,"cc":1},
        {"cd":(1-I)/2,"dc":(1+I)/2},{"aa":1,"bd":(1-I)/2,"db":(1+I)/2}]
    assert R==word_matrix(expected)


if __name__=="__main__":
    open_chart()
    axes()
    print("PASS U111 boundary: all nonzero mixed corrections excluded; both axes contain one Ore class")
