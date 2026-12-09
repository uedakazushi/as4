"""Check all full-adjacent supports of a nonzero alternating two-plane pencil."""

from itertools import product

import sympy as sp

from verify_semisimple_direct339_separated_mixed_full_planes import cyclic_defects, data


A,B,c,k = sp.symbols("A B c k")
F,_ = data(A,c,B,sp.eye(2))


def adjacent(e,e1,h):
    cross = e*h*e1.T
    return sp.Matrix(4,4,lambda m,n:-cross[2*(m%2)+n//2,2*(m//2)+n%2])


def verify():
    i=sp.eye(4)
    es=i[:,[0,3]]
    es1=i[:,[1,2]]
    et=i[:,0].row_join(i[:,1]+i[:,2])
    et1=i[:,0].row_join(i[:,1]-i[:,2])
    a,b,d,f=sp.symbols("a b d f")
    hs=sp.Matrix([[a,b],[d,f]])
    assert sp.factor(adjacent(es,es1,hs).det())==-a*b*d*f
    assert sp.factor(adjacent(et,et1,hs).det())==-f**4
    g=adjacent(es,es1,sp.Matrix([[1,1],[k,k+1]]))
    eq=cyclic_defects(g.T*F.adjugate()*g)
    p=A*(k+1)-B
    row=(4*k+2)*A*B-(k+1)*c*c-2*k-1
    gens=[k*(c+1)*p,(c-1)*p,2*p*(A*(k+1)+B),row]
    assert eq==({0}|{sp.factor(s*e) for e in gens for s in (-1,1)})
    discr=c*c-(2*k+1)*(2*A*A-1/(k+1))
    assert sp.factor(row.subs(B,(k+1)*A)+(k+1)*discr)==0
    assert sp.factor(F.det().subs(B,(k+1)*A)-discr+2*A*A+k/(k+1))==0
    g=adjacent(et,et1,sp.diag(-1,1))
    eq=cyclic_defects(g.T*F.adjugate()*g)
    gens=[2*B*c,2*c,2*c*(A+B),-4*A*B+2*B*B+c*c+2]
    assert eq==({0}|{sp.factor(s*e) for e in gens for s in (-1,1)})
    g=adjacent(es,es1,sp.eye(2))
    desired=sp.zeros(4)
    desired[1,1],desired[2,2]=2*B**2,2*A**2
    desired[1,2]=desired[2,1]=c*c+1-2*A*B
    assert (g.T*F.adjugate()*g-desired).applyfunc(sp.expand)==sp.zeros(4)
    # Mixed words in this diagonal chart contain exactly one of each V letter.
    rows_nonzero=[(a,b) for a,b in product(range(4),repeat=2) if g[a,b]!=0]
    assert {b for _,b in rows_nonzero}=={1,2}
    print("PASS rank-two Segre pencils: ruling obstruction, four-entry or tangent full-adjacent inverse equations and complete diagonal CY slice")


if __name__=="__main__":
    verify()
