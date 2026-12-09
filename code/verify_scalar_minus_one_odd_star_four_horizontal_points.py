"""Four reduced horizontal points of the semisimple star. Exact rank and Koszul gates."""
from itertools import combinations_with_replacement, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from exact_gaussian_univariate import GaussianUnivariateField
from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_one_odd_remaining_rank_five import signs


ii=sp.I
h,n=sp.symbols("h n", nonzero=True)
k=ii/h
m=(h*h-1)*n
o=-1-n
xyz=sp.eye(4)
x,y,z,t=[xyz[:,j] for j in range(4)]
letters=[x,y,z,t]


def multiply(a,b):
    x0,y0,z0,t0=a
    x1,y1,z1,t1=b
    q1=x0*x1+y0*y1
    q2=y0*y1+z0*z1
    return sp.Matrix([x0*t1+t0*x1-y0*z1+z0*y1,
                      h*q1-z0*x1+x0*z1,
                      k*(q1-q2)-x0*y1+y0*x1,
                      h*(y0*t1+t0*y1)+k*(z0*t1+t0*z1)+m*q1+n*q2,
                      -k*(z0*t1+t0*z1)+n*q1+o*q2,
                      x0*t1-t0*x1+k*(z0*x1-x0*z1)-h*(x0*y1-y0*x1)])


def columns(vs):
    return sp.Matrix.hstack(*vs) if vs else sp.zeros(6,0)


def products(space):
    return columns([multiply(u,v) for u in space for v in letters])


def native():
    words=list(product(range(4),repeat=2))
    sym=list(combinations_with_replacement(range(4),2))
    skew=[(1,2),(2,0),(0,1),(0,3),(1,3),(2,3)]
    p=[sp.zeros(4)for _ in range(5)]
    for i in range(3):
        p[i][i,3]=p[i][3,i]=1
    p[3]=sp.diag(1,1,0,0)
    p[4]=sp.diag(0,1,1,0)
    a,b,c,d,e,f,g,H,I,j,K,l,M,N,O=sp.symbols("a:o")
    vals=(a,b,c,d,e,f,g,H,I,j,K,l,M,N,O)
    gram=sp.zeros(5)
    for coefficient,(r,s) in zip(vals,combinations_with_replacement(range(5),2)):
        gram[r,s]=gram[s,r]=coefficient
    base=sp.Matrix([[F[r,s] for F in p] for r,s in sym])
    sq=base*gram*base.T
    def entry(r,s,u,v):
        return sq[sym.index(tuple(sorted((r,s)))),sym.index(tuple(sorted((u,v))))]
    def odd(r,s,u,v):
        return signs.get((r,s,u,v),0)*(int(r==3)-int(s==3)+int(u==3)-int(v==3))
    curve=sp.Matrix([[entry(r,v,s,u)-entry(r,u,s,v)for u,v in skew]for r,s in skew])
    mixed=sp.Matrix([[sp.Rational(odd(r,s,u,v)+odd(s,r,u,v),2)for u,v in skew]for r,s in sym])
    piv=list(base.T.rref()[1])
    mixed=base[piv,:].inv()*mixed[piv,:]
    assert mixed==sp.diag(-sp.eye(3),sp.zeros(2,3))
    assert curve[:3,:3]==sp.diag(-N-O,-N,-M-N)
    assert curve[:3,3:]==sp.Matrix([[0,-K-l,I],[K,0,-e],[-H,d+e,0]])
    assert curve[3:,3:]==gram[:3,:3]
    src=gram.row_join(mixed).col_join(mixed.T.row_join(curve))
    coords=sp.zeros(16,11)
    for pos,(r,s)in enumerate(words):
        coords[pos,:5]=base[sym.index(tuple(sorted((r,s)))),:]
    for pos,(r,s)in enumerate(skew):
        coords[4*r+s,5+pos]=1
        coords[4*s+r,5+pos]=-1
    values={a:1,b:0,c:0,d:0,e:0,f:0,g:0,H:h,I:0,j:0,K:k,l:-k,M:m,N:n,O:o}
    selected=(coords*src).subs(values)[:,[0,1,2,3,4,8]]
    assert (selected-products(letters).T).applyfunc(sp.factor).is_zero_matrix


def filtration():
    p=sp.Matrix([1,-ii,1,0])
    q=sp.Matrix([1,ii,-1,0])
    pp=sp.Matrix([-ii*h,1-h,0,h-1])
    qq=sp.Matrix([-ii*h,h+1,0,h+1])
    nodes={"0":[],"T":[t],"P":[p],"Q":[q],"TP":[t,p],"TQ":[t,q],"K":[p,pp],
           "J":[q,qq],"U":[t,p,z],"V":[t,q,y],"W":letters}
    dims={0:0,1:3,2:5,3:6,4:6}
    delta=h**2*(n+1)-1
    tests={
        "T":((3,4,5),(0,1,2),ii*h**3),"P":((1,4,5),(0,2,3),-h*h*delta),
        "Q":((1,4,5),(0,2,3),h*h*delta),"TP":((0,2,3,4,5),(0,1,2,6,7),-2*h**4),
        "TQ":((0,2,3,4,5),(0,1,2,6,7),2*h**4),
        "K":((0,1,3,4,5),(1,3,5,6,7),-ii*h**6*delta),
        "J":((0,1,3,4,5),(1,3,5,6,7),-ii*h**6*delta),
        "U":(range(6),(5,6,7,9,10,11),-ii*h**4*delta),
        "V":(range(6),(5,6,7,9,10,11),-h**6*delta)}
    edges=[("0",t,"T"),("0",p,"P"),("0",q,"Q"),("T",p,"K"),("T",q,"J"),
           ("P",pp,"TQ"),("Q",qq,"TP"),("TP",z,"V"),("TQ",y,"U"),("U",x,"W")]
    for name,(rr,cc,want)in tests.items():
        mat=(h*products(nodes[name])).applyfunc(sp.cancel)
        assert DomainMatrix.from_Matrix(mat).rank()==dims[len(nodes[name])]
        assert sp.cancel(mat[list(rr),list(cc)].det(method="domain-ge")-want)==0, (name,sp.factor(mat[list(rr),list(cc)].det(method="domain-ge")),want)
        if len(nodes[name])==1:
            rev=(h*columns([multiply(v,nodes[name][0])for v in letters])).applyfunc(sp.cancel)
            assert sp.cancel(rev[list(rr),list(cc)].det(method="domain-ge")+want)==0, name
    for source,extra,colon in edges:
        mat=products(nodes[source]).row_join(columns([multiply(extra,w)for w in nodes[colon]]))
        assert DomainMatrix.from_Matrix((h*mat).applyfunc(sp.cancel)).rank()==dims[len(nodes[source])]
    # The moving generators pp and qq are independent from p and q for all h!=0.
    assert pp[0]!=0 and qq[0]!=0 and pp[2]==qq[2]==0 and p[2]*q[2]!=0


def bad_curve():
    coeff=products(letters).subs(n,1/h**2-1)
    field=GaussianUnivariateField(h)
    rels=[[(j//4,j%4,field(coeff[r,j]))for j in range(16)if coeff[r,j]!=0]for r in range(6)]
    dims,_=hilbert(rels,field,4)
    assert dims==[1,4,10,20,36]


if __name__=="__main__":
    native()
    filtration()
    bad_curve()
    print("PASS: six original relations, all closed Koszul gates, exact generic degree-four obstruction")
