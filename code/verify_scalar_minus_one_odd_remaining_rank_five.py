"""The nilpotent partitions (2,1)+1 and (3,1) in the mixed rank-five chart."""
from itertools import combinations, combinations_with_replacement, permutations, product

import sympy as sp
from flint import fmpq

from verify_scalar_minus_two_even_secant_twisted_cubic_growth import advance


a,b,c,d,e,f,g,h,i,j,k,l,m,n,o = vars15 = sp.symbols("a:o")
symmetric = list(combinations_with_replacement(range(4),2))
skew = list(combinations(range(4),2))
signs = {p:(-1)**sum(p[u]>p[v] for u,v in skew) for p in permutations(range(4))}


def native(kind):
    action = sp.zeros(4)
    if kind == "mixed":
        action[0,2] = action[3,3] = 1
    else:
        action[0,1] = action[1,2] = 1

    def odd(*word):
        return sum((-1)**pos*action[word[pos],f0]*signs.get(word[:pos]+(f0,)+word[pos+1:],0)
                   for pos,f0 in product(range(4),repeat=2))

    mixed = sp.Matrix([[(odd(u,v,w,z)+odd(v,u,w,z))/2 for w,z in skew]
                       for u,v in symmetric])
    rows,cols = list(mixed.T.rref()[1]),list(mixed.rref()[1])
    assert len(rows)==len(cols)==5
    basis = mixed[:,cols]*mixed[rows,cols].inv()
    gram = sp.zeros(5)
    for coeff,(u,v) in zip(vars15,combinations_with_replacement(range(5),2)):
        gram[u,v] = gram[v,u] = coeff
    sch = basis*gram*basis.T

    def sym(u,v,w,z):
        return sch[symmetric.index(tuple(sorted((u,v)))),symmetric.index(tuple(sorted((w,z))))]

    curvature = sp.Matrix([[sym(u,z,v,w)-sym(u,w,v,z) for w,z in skew] for u,v in skew])
    words = list(product(range(4),repeat=2))
    full = sp.Matrix([[sym(u,v,w,z)+sym(u,z,v,w)-sym(u,w,v,z)+odd(u,v,w,z)
                       for w,z in words] for u,v in words])
    order = cols+[u for u in range(6) if u not in cols]
    inverse = mixed[rows,cols].inv()
    change = sp.eye(6)
    change[:5,-1] = -inverse*mixed[rows,[order[-1]]]
    curv = change.T*curvature[order,order]*change
    sym0 = inverse*gram*inverse.T
    small = (sp.eye(5)-curv[:5,:5]*sym0).row_join(curv[:5,5]).col_join(
        (-curv[5,:5]*sym0).row_join(curv[5:,5:]))
    return [symmetric[u] for u in rows],gram,small.applyfunc(sp.expand),full


def mixed():
    rows,gram,minor,full = native("mixed")
    assert rows == [(0,0),(0,1),(0,3),(1,3),(2,3)]
    assert list(minor[:,5]) == [0,0,l,0,n,o]
    assert list(minor[3,:]) == [i**2,-h*i,f*i,g*i+i**2+1,-b*i/2,0]
    gates = {l:0,n:0,o:0}
    v = minor.subs(gates)
    assert v[0,0].subs(i,0)==1-e*h/2 and v[1,1].subs(i,0)==1-e*h
    eq = i**2*v-v[:,0]*v[3,:]
    pivot = {d:(e*h-2)/i,b:e*f/i,a:e**2*f/i**2,c:e*(g*i-1)/i**2}
    assert eq[1,:].subs(pivot).applyfunc(sp.factor).is_zero_matrix
    red = eq.subs(pivot).applyfunc(sp.factor)
    assert sp.expand(red[0,3]+(i-1)*(i+1))==0
    assert sp.expand(red[0,2]+f*i*(i**2+1))==0
    assert sp.expand(red[4,1]-i*m*(i**2+1))==0
    assert sp.expand(red[2,3]+(i**2+1)*(e*k-i*j))==0
    A,B,C,D,E,F = sp.symbols("A B C D E F", nonzero=True)
    # Columns are x², {x,y}, {x,q}, {y,q}, {p,q}.
    G = sp.Matrix([[A*A,2*A*B,0,0,0],[0,A*C,0,0,0],
                   [0,0,A*F,B*F,D*F],[0,0,0,C*F,E*F],[0,0,0,0,A*F]])
    for sig,coef in product((-1,1),(0,1)):
        normal = {**gates,a:0,b:0,f:0,m:0,i:sig,
                  c:e*(sig*g-1),d:sig*(e*h-2),j:sig*e*k}
        assert eq.subs(normal).applyfunc(sp.expand).is_zero_matrix
        orbit = G*gram.subs(normal)*G.T/(A*A*C*F)
        for expr,want in [(orbit[0,4],(A*e+2*B*sig)/C),(orbit[1,3],(C*h+E*sig)/A),
                          (orbit[1,2],g+(B*h+D*sig)/A),(orbit[2,3],F*k/A)]:
            assert sp.simplify(expr-want)==0
        point = {**dict.fromkeys(vars15,0),i:sig,d:-2*sig,k:coef}
        M = full.subs(point)
        relations = [{divmod(index,4):fmpq(int(val)) for index,val in enumerate(column) if val}
                     for column in M.columnspace()]
        image = [{u:fmpq(1)} for u in range(4)]
        dim2,image = advance(4,1,image,relations)
        dim3,_ = advance(dim2,4,image,relations)
        assert dim2==10 and dim3>20


def single_eigenvalue():
    rows,_,minor,full = native("nil")
    assert rows == [(0,0),(0,1),(0,2),(0,3),(1,3)]
    assert list(minor[:,5]) == [-2*j,0,l,0,0,0]
    assert list(minor[4,:]) == [l*o,-l*n,l**2,i*l,1-e*l/2,0]
    assert full.subs({j:0,l:0})[[6,9,10],:].is_zero_matrix


if __name__ == "__main__":
    mixed()
    single_eigenvalue()
    print("PASS: both native rank-five pivots, all four rational orbit obstructions and free-growth quotient")
