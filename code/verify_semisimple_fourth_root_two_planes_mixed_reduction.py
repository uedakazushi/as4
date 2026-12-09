"""Both mixed projections of rank two: four excluded types and finite parameter charts."""
from itertools import combinations
import sympy as S
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import MIXED,PURE,X
from semisimple_fourth_root_two_planes_mixed_rank import mixed,pure_equations,z
from verify_semisimple_fourth_root_two_planes_opposite_flag import sing
from verify_x_full22 import exact_hilbert_from_coefficients


def relations(slot,swap,sub,field):
    f,m,_=mixed(slot,swap)
    rel=[]
    for mat,words in ((f,PURE),(m,MIXED)):
        q=mat.subs(sub).applyfunc(S.expand)
        echelon,pivots=DomainMatrix.from_Matrix(q).convert_to(field).rref()
        for row in echelon.to_list()[:len(pivots)]:
            rel.append([("abcd".index(w[0]),"abcd".index(w[1]),v) for w,v in zip(words,row) if v])
    assert len(rel)==6
    return rel


def native(slot,swap,sub,field,degree):
    return exact_hilbert_from_coefficients(relations(slot,swap,sub,field),field,degree)[0]


def rank_equations(slot,swap):
    eq=pure_equations(slot,swap)
    return ["ring R=(0,i),(c0,c1,c6,c29,c30,c31,z,iv),dp;minpoly=i^2+1;",
            "ideal E=iv*z-1,"+",".join(sing(x) for x in eq)+";ideal G=std(E);"]


def transverse():
    a,b=S.symbols("a b")
    field=S.QQ_I.frac_field(a,b,z)
    for swap in (0,1):
        lines=rank_equations(4,swap)+["ideal A=c1,c29,c30,c31,z*iv-1;ideal B=c0,c1,c6,c30,z*iv-1;",
                "ideal J=intersect(A,B);int n;int ok=1;for(n=1;n<=size(J);n++){if(reduce(J[n]^4,G)!=0){ok=0;}}",
                'if(ok && size(reduce(E,std(A)))==0 && size(reduce(E,std(B)))==0){print("EXHAUSTED");}']
        singular_reduction(lines,"EXHAUSTED")
        for vals in ((a,0,b,0,0,0),(0,0,0,a,0,b)):
            sub=dict(zip([X[j] for j in (0,1,6,29,30,31)],vals))
            assert native(4,swap,sub,field,3)==[1,4,10,22]


def inverse_pencil():
    a,b=S.symbols("a b")
    u=S.Matrix([1,0,0,1])
    for v in (S.Matrix([a,0,0,b]),S.Matrix([a,1,0,a])):
        mat=u*v.T+v*u.T
        mat[0,3],mat[1,2]=mat[1,2],mat[0,3]
        mat[3,0],mat[2,1]=mat[2,1],mat[3,0]
        minors=[mat.extract(x,y).det() for x in combinations(range(4),3) for y in combinations(range(4),3)]
        if v[1]==0:
            basis=S.groebner(minors,a,b)
            assert basis.reduce((a+b)**4)[1]==0
        else:
            assert S.gcd_list(minors).as_poly(a).monic().as_expr()==a


if __name__=="__main__":
    inverse_pencil()
    transverse()
    singular_reduction(rank_equations(1,1)+['if(reduce(1,G)==0){print("EMPTY");}'],"EMPTY")
    print("PASS: mixed rank two, full finite pencil reduction, transverse and tangent-swap exclusions")
