"""Rank-six restrictions on the five pure-lift types for T of partition (2,2)."""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp
from verify_scalar_minus_one_odd_remaining_rank_five import signs


a,b,c,d,e,f,g,h,i,j,k,l,m,n,o = vals = sp.symbols("a:o")


def native(kind):
    tmat = sp.zeros(4)
    tmat[0,2] = tmat[1,3] = 1
    skew = list(combinations(range(4),2))
    sym = list(combinations_with_replacement(range(4),2))
    forms = [sp.zeros(4) for _ in range(5)]

    def enter(pos,a,b,value=1):
        forms[pos][a,b] = forms[pos][b,a] = value

    for z,(u,v) in enumerate([(0,0),(0,1),(1,1),(0,3)]):
        enter(z,u,v)
    enter(3,1,2,-1)
    if kind == "0a":
        enter(4,0,2)
    if kind == "0b":
        enter(4,0,3)
        enter(4,1,2)
    if kind in ("1a","1b"):
        enter(4,2,2)
    if kind=="1b":
        enter(4,1,3)
    if kind=="2":
        enter(4,2,3)

    def odd(*w):
        return sum((-1)**pos*tmat[w[pos],z]*signs.get(w[:pos]+(z,)+w[pos+1:],0)
                   for pos,z in product(range(4),repeat=2))

    gram = sp.zeros(5)
    for coef,(u,v) in zip(vals,combinations_with_replacement(range(5),2)):
        gram[u,v]=gram[v,u]=coef
    basis = sp.Matrix([[F[r,s] for F in forms] for r,s in sym])
    entire = basis*gram*basis.T
    def part(r,s,u,v):
        return entire[sym.index(tuple(sorted((r,s)))),sym.index(tuple(sorted((u,v))))]

    curve = sp.Matrix([[part(r,v,s,u)-part(r,u,s,v) for u,v in skew] for r,s in skew])
    mixed = sp.Matrix([[(odd(r,s,u,v)+odd(s,r,u,v))/2 for u,v in skew] for r,s in sym])
    rows = list(basis.T.rref()[1])
    mixed = basis[rows,:].inv()*mixed[rows,:]
    assert list(mixed[4,:])==[0]*6
    pivots=list(mixed[:4,:].rref()[1])
    order=pivots+[q for q in range(6) if q not in pivots]
    change=sp.eye(6)
    inv=mixed[:4,pivots].inv()
    change[:4,4:]=-inv*mixed[:4,order[4:]]
    curve=change.T*curve[order,order]*change
    top=inv*gram[:4,:4]*inv.T
    vec=inv*gram[:4,4]
    result=sp.zeros(7)
    result[0,:4],result[0,4]=vec.T,gram[4,4]
    result[1:5,:4],result[1:5,4]=sp.eye(4)-curve[:4,:4]*top,-curve[:4,:4]*vec
    result[5:,:4],result[5:,4]=-curve[4:,:4]*top,-curve[4:,:4]*vec
    result[1:,5:]=curve[:,4:]
    return result.applyfunc(sp.expand)


def test():
    tables={name:native(name) for name in ("0a","0b","1a","1b","2")}
    axes={
        "0a":([0,l,-2*n,-m,0,2*m,0],[0,-m,0,0,0,0,0]),
        "0b":([0,-2*i,0,-m-2*n-o,0,2*m+2*o,0],[0,-m+o,0,0,0,0,0]),
        "1a":([0,0,-i,-m,0,-l+2*m,0],[0,-m,n,0,0,0,0]),
        "1b":([0,e,-i,-m,-2*n,-l+2*m,o],[0,-m,n,0,0,o,0]),
        "2":([0,0,e,-i-m,-l,2*i+2*m,0],[0,-m,0,n,0,0,o])}
    for key,(left,right) in axes.items():
        assert list(tables[key][:,5])==left and list(tables[key][:,6])==right
    pts=[
        ("0b",{o:-m,n:0},(1,6),(0,4),[(6,0,2*m*m)]),
        ("1a",{m:0,l:0},(2,6),(0,0),[(4,1,-k*k/2),(4,3,1-d*k/2)]),
        ("2",{e:0,l:0,i:-m},(6,6),(0,4),[(4,1,-k*k/2),(2,1,1-d*k/2)]),
        ("2",{e:0,l:0,i:-m,o:0},(1,6),(0,2),[(4,1,-k*k/2),(2,1,1-d*k/2)]),
        ("2",{e:0,l:0,i:0,m:0,o:0},(3,6),(0,0),[(4,1,-k*k/2),(2,1,1-d*k/2)]),
        ("2",{m:0,n:0,o:0},(2,5),(0,3),[(3,4,(e*l-i*i)/2)]),
        ("2",{m:0,n:0,o:0,e:0,l:0},(3,5),(0,2),[(5,4,-i*i)])]
    for key,sub,first,second,targets in pts:
        H=tables[key].subs(sub)
        for r,s in (first,second):
            assert H[r,s]!=0
            H=H-H[:,s]*H[r,:]/H[r,s]
        assert all(sp.factor(H[r,s]-value)==0 for r,s,value in targets)


if __name__ == "__main__":
    test()
    print("PASS: five normalized lifts, original mixed columns, seven two-pivot residual tests")
