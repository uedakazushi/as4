"""The one-pure rank-two branch: flat PBW on GL2 and exclusion of singular quadrics."""
from itertools import product
import sympy as S
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import EVEN,ODD,K,MIXED,PURE,X
from verify_semisimple_fourth_root_two_planes_diagonal_flag import BASE
from verify_semisimple_fourth_root_two_planes_opposite_flag import sing
from verify_x_full22 import exact_hilbert_from_coefficients

I=S.I


def source(q):
    vals={X[0]:1,**{X[j]:0 for j in (1,6,29,30,31)}}
    g=S.Matrix([0,1,I,0])*S.Matrix(1,4,list(q))
    for a,b in product(range(4),repeat=2):
        ent=EVEN[a,b+4]
        var,=ent.free_symbols
        vals[var]=g[a,b]/ent.coeff(var)
    return EVEN.subs(vals),ODD.subs(vals),vals


def source_checks():
    p,q,r,s=S.symbols("p q r s")
    f,m,_=source([p,q,r,s])
    c=m[:4,4:]
    assert S.factor(c.det())==-(p*s-q*r)**2
    assert f.rank()==2
    rows=S.Matrix([[0,1,I,0,0,0,0,0],[1,0,0,0,-p,-q,-r,-s]])
    # Reversed sign of Q if the normalized top uses -a^2 on its b a row.
    if f.col_join(rows).rank()!=2:
        rows[1,4:]=S.Matrix([[p,q,r,s]])
    assert f.col_join(rows).rank()==2
    assert rows[1,4]==-p


CASES={
 "A":"c28,c27,c19,c18,c17,c14^2+i,c13*c14-c12*c26,c11*c14^2-c12^2*c26",
 "B":"c28,c27,c26,c19,c18,c17,c13,c11",
 "C":"c28,c26,c19,c17,c14,c13,c12,c11",
 "D":"c28,c19,c17,c14,c12,c18^2-i,c13*c18-c11*c27,c26*c18^2-c11*c27^2",
 "G":"c27,c26,c18,c13,c11,c14^2-i,c14*c19-c12*c28,c17*c14^2-c12^2*c28",
 "H":"c26,c14,c13,c12,c11,c18^2+i,c18*c19-c17*c27,c28*c18^2-c17*c27^2",
}


def rank_one_sets():
    _,m,_=source([0,1,0,0])
    rings=BASE+["matrix M[8][8]="+",".join(sing(v) for v in m)+";ideal E=minor(M,5);ideal V=std(E);"]
    cases=CASES.copy()
    for e,name in ((1,"P"),(-1,"Q")):
        cases[name]=(f"2*c18-({e})*i,2*c14+({e})*i,4*c11*c28+1,2*c19*c27-({e})*i*c28,"
                     f"c17*c28-c19^2,c26*c28-c27^2,2*c13*c28-({e})*i*c27,2*c12*c28+({e})*i*c19")
    for k,eq in cases.items():
        rings.append(f"ideal {k}={eq};")
    rings.append("ideal J=intersect(A,B);")
    for k in list(cases)[2:]:
        rings.append(f"J=intersect(J,{k});")
    rings+=["int n;int ok=1;for(n=1;n<=size(J);n++){if(reduce(J[n]^4,V)!=0){ok=0;}}",
            'if(ok && '+' && '.join(f"size(reduce(E,std({k})))==0" for k in cases)+'){print("EXHAUSTED");}']
    singular_reduction(rings,"EXHAUSTED")


def at_dense_points():
    f,m,_=source([0,1,0,0])
    h=S.sqrt(2)*(1+I)/2
    g=I*h
    v=S.Symbol("v")
    examples=[
        ({12:1,26:1,13:1/g,11:1/g**2,14:g},4,37),
        ({12:1,14:v},3,21),({27:1,18:v},3,21),
        ({11:1,27:1,13:1/h,26:1/h**2,18:h},4,37),
        ({14:h,28:1,12:1,19:1/h,17:1/h**2},4,37),
        ({18:g,17:1,27:1,19:1/g,28:1/g**2},4,37),
    ]
    for e in (1,-1):
        b=e*I/2
        examples.append(({28:1,19:1,27:b,18:b,14:-b,17:1,26:b*b,
                          11:-S.Rational(1,4),13:b*b,12:-b},5,59))
    for vals,degree,expected in examples:
        field=S.QQ_I.frac_field(v) if degree==3 else S.QQ.algebraic_field(h) if degree==4 else S.QQ_I
        sub={z:vals.get(int(str(z)[1:]),0) for z in K.free_symbols}
        rel=[]
        for mat,words in ((f,PURE),(m.subs(sub),MIXED)):
            mat=mat.applyfunc(S.expand_complex if v not in mat.free_symbols else S.expand)
            dm=DomainMatrix.from_Matrix(mat).convert_to(field)
            echelon,pivots=dm.rref()
            for row in echelon.to_list()[:len(pivots)]:
                rel.append([("abcd".index(w[0]),"abcd".index(w[1]),a) for w,a in zip(words,row) if a])
        assert len(rel)==6
        assert exact_hilbert_from_coefficients(rel,field,degree)[0][-1]==expected


if __name__=="__main__":
    source_checks()
    rank_one_sets()
    at_dense_points()
    print("PASS: exactly-one-pure rank-two case; all eight native singular-quadric components excluded")
