"""Completion of horizontal pencils: binary Ore branch and double base point."""
from itertools import combinations_with_replacement, product

import sympy as sp

from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_one_odd_remaining_rank_five import signs


skew=[(1,2),(2,0),(0,1),(0,3),(1,3),(2,3)]
sym=list(combinations_with_replacement(range(4),2))
x,y,z=sp.eye(3).columnspace()
A,B,C,D,E,F=sp.symbols("A B C D E F")
m,n,o,delta,r,s=sp.symbols("m n o delta r s")
cos=sp.Matrix([[m,n],[n,o]])


def native(q1,q2,vec,horiz,vertical_square=0,first_vertical_square=0,full_tensor=False):
    p=[sp.zeros(4)for _ in range(5)]
    for i in range(3):
        p[i][i,3]=p[i][3,i]=1
    p[3][:3,:3]=q1
    p[4][:3,:3]=q2
    p[3][3,3]=first_vertical_square
    p[4][3,3]=vertical_square
    gram=horiz.row_join(vec).col_join(vec.T.row_join(cos))
    b=sp.Matrix([[Q[a,c] for Q in p]for a,c in sym])
    full=b*gram*b.T
    def val(a,c,d,e):
        return full[sym.index(tuple(sorted((a,c)))),sym.index(tuple(sorted((d,e))))]
    def odd(a,b,c,d):
        return signs.get((a,b,c,d),0)*(int(a==3)-int(b==3)+int(c==3)-int(d==3))
    cv=sp.Matrix([[val(a,d,b,c)-val(a,c,b,d)for c,d in skew]for a,b in skew])
    ki=sp.Matrix([[sp.Rational(odd(a,b,c,d)+odd(b,a,c,d),2)for c,d in skew]for a,b in sym])
    coords=sp.zeros(16,11)
    for i,(a,c)in enumerate(product(range(4),repeat=2)):
        coords[i,:5]=b[sym.index(tuple(sorted((a,c)))),:]
    for i,(a,c)in enumerate(skew):
        coords[4*a+c,5+i]=1
        coords[4*c+a,5+i]=-1
    cut=-sp.eye(3)
    cut=sp.diag(cut,sp.zeros(2,3))
    assert b*cut==ki
    image=coords*(gram.row_join(cut).col_join(cut.T.row_join(cv)))
    return cv,image*coords.T if full_tensor else image


def horizontal_shape():
    X,Y,Z,U,V,W=sp.symbols("X Y Z U V W")
    q1=sp.Matrix([[A,B,X],[B,C,Y],[X,Y,Z]])
    q2=sp.Matrix([[D,E,U],[E,F,V],[U,V,W]])
    vec=sp.Matrix.hstack(x,y)
    cv,_=native(q1,q2,vec,delta*z*z.T)
    assert cv[:3,3:]==sp.Matrix([[U,V,W],[-X,-Y,-Z],[B-D,C-E,Y-U]])
    # Nonzero A_zz=1 and coefficients of z² normalized to (1,0).
    q1=sp.Matrix([[A,B,0],[B,C,0],[0,0,1]])
    q2=sp.Matrix([[B,C,0],[C,D,0],[0,0,0]])
    cv,_=native(q1,q2,vec,z*z.T)
    F0=cv[:2,5]
    reduced=cos+cv[:2,:2]-F0*F0.T
    assert (reduced-sp.Matrix([[(1-C)*m-D*n,B*m+(C+1)*n],
                               [B*m+(C+1)*n,o-1-A*m-B*n]])).applyfunc(sp.expand).is_zero_matrix
    last=(cv[2,2]-1).subs(o,1+A*m+B*n).expand()
    eqs=[reduced[0,0],reduced[0,1],last]
    coeff=sp.Matrix([[a.diff(m),a.diff(n),a.subs({m:0,n:0})]for a in eqs])
    assert sp.factor(coeff.det()+(B*D-C**2+1)**2)==0


def double():
    u,v=sp.symbols("u v")
    q1=sp.diag(0,1,1)
    q2=sp.Matrix([[0,1,0],[1,0,0],[0,0,0]])
    vec=sp.Matrix([[u,0],[v,u],[0,0]])
    cv,source=native(q1,q2,vec,z*z.T)
    r0=cv[:2,5]
    eq=cos+vec[:2,:].T*(cv[:2,:2]-r0*r0.T)*vec[:2,:]
    assert cv[2,2]==o
    assert (eq-sp.Matrix([[(1-u*u)*m+2*n*u*v,n*(u*u+1)],
                          [n*(u*u+1),o-u**4]])).applyfunc(sp.expand).is_zero_matrix
    positive=source.subs({u:1,n:0,o:1})
    relations=sp.zeros(16,6)
    entries=[[(1,1),(11,-1)],[(2,1),(6,v),(8,-1),(9,-v),(11,1),(14,-1)],
             [(3,1),(6,m),(9,-m),(11,-v),(12,1),(14,v)],[(4,1),(14,1)],
             [(5,1),(6,-1),(9,1),(10,1)],[(7,1),(11,1),(13,1),(14,-1)]]
    for j,rs in enumerate(entries):
        for w,c in rs:
            relations[w,j]=c
    rr=[1,2,3,4,5,7]
    assert (relations*positive[rr,:]-positive).applyfunc(sp.expand).is_zero_matrix
    bad=source.subs({u:sp.I,v:1,n:n,m:-sp.I*n,o:1})
    # Rank is six on this whole chart. Columns 0..4 and the nonzero pure-skew zt column span.
    cols=[0,1,2,3,4,10]
    source6=bad[:,cols]
    assert source6.rank()==6 and bad.row_join(source6).rank()==6
    field=GaussianUnivariateField(n)
    relations=[[(j//4,j%4,field(col[j]))for j in range(16)if col[j]!=0]for col in source6.columnspace()]
    dims,_=hilbert(relations,field,4)
    assert dims[:4]==[1,4,10,20] and dims[4]>=37


if __name__=="__main__":
    horizontal_shape()
    double()
    print("PASS: horizontal curvature, squared determinant and double-point Hilbert boundary")
