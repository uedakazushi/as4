"""Eight centered presentations over two quartics, their PBW bases and two graded isomorphism classes."""
from functools import lru_cache
from itertools import product
import sympy as sp
from flint import fmpq,fmpq_mat
from verify_scalar_minus_zero_simple_one_binary import (
    EDGES,Q,U,Z,arrow,native_blocks,normalized_system,relations,run_singular,spectrum,
)

s=Q[2]
GRAPH=((0,2),(1,3),(2,0),(3,1))
MASK=45
FAMILIES=(36*s**4+168*s**2+121,36*s**4+456*s**2+121)
Z_NUM=605+156*s**2-36*s**4
Z_DEN=312*s**2+968


def coefficients(z):
    u12=(-12*s**3*z+30*s**3+15*s)/11
    return {Q[0]:(12*s**3*z-30*s**3+7*s)/44,Q[1]:(-36*s**3*z+90*s**3+111*s)/44,Q[2]:s,
            U[0]:(-540*s**3*z+1278*s**3-624*s*z+1449*s)/88,U[2]:u12,U[3]:u12,
            U[5]:(12*s**3*z-6*s**3+208*s*z-141*s)/66,
            arrow((0,2)):sp.S.One,arrow((1,3)):sp.S.One,
            arrow((2,0)):(2-4*z)/3,arrow((3,1)):(2-4*z)/3}


def all_points():
    roots,units,group,eqs=spectrum(True)
    free,polys=normalized_system(eqs,units,MASK,GRAPH,False)
    iv=sp.Symbol('iv')
    targets=[2*Z**2-6*Z+3,Z_DEN*Z-Z_NUM,sp.prod(FAMILIES)]
    targets.extend(sp.together(v-expr).as_numer_denom()[0] for v,expr in coefficients(Z).items()
                   if v in free or v in Q)
    run_singular(free+list(Q)+[Z,iv],polys+[iv*sp.prod(units)*sp.prod(free)-1],targets)
    assert sp.gcd(Z_DEN,sp.prod(FAMILIES))==1
    assert len(sp.factor_list(sp.prod(FAMILIES))[1])==2
    assert all(sp.Poly(f,s).is_irreducible for f in FAMILIES)
    roots_twice=sp.resultant(2*Z**2-6*Z+3,Z_DEN*Z-Z_NUM,Z)
    assert sp.Poly(roots_twice,s).monic()==sp.Poly(sp.prod(FAMILIES),s).monic()
    edges={EDGES[i] for i in range(6) if MASK>>i&1}
    symmetry=[p for p in group if {tuple(sorted((p[a],p[b]))) for a,b in edges}==edges and
              {(p[a],p[b]) for a,b in GRAPH}==set(GRAPH)]
    assert set(symmetry)=={(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)}
    return symmetry


def regularity(f,symmetry):
    degree=sp.degree(f,s)

    @lru_cache(None)
    def red(expr):
        num,den=sp.cancel(expr).as_numer_denom()
        return sp.rem(num*sp.invert(den,f,s),f,s)

    @lru_cache(None)
    def block(value):
        return [[fmpq(str(sp.rem(value*s**j,f,s).expand().coeff(s,l))) for l in range(degree)]
                for j in range(degree)]

    def rank(matrix):
        rational=[sum((block(c)[j] for c in matrix.row(i)),[]) for i in range(matrix.rows) for j in range(degree)]
        result=fmpq_mat(rational).rank()
        assert result%degree==0
        return result//degree

    z=red(Z_NUM/Z_DEN)
    roots=(sp.S.Zero,sp.S.One,z,1-z)
    assert all(red(roots[i]-roots[j])!=0 for i,j in EDGES)
    assert red(2*z-1)!=0
    names,G,O,C=native_blocks(roots)
    sub={sp.Symbol(n):0 for n in names}
    actual={v:red(x) for v,x in coefficients(z).items()}
    assert all(value!=0 for v,value in actual.items() if v not in Q)
    sub.update(actual)
    gram=G.xreplace(sub)
    assert (gram*O.inv().T*C.xreplace(sub)-O).applyfunc(red).is_zero_matrix
    M=relations(roots,gram).applyfunc(red)
    first,second={0,2},{1,3}
    mixed=[i for i,e in enumerate(EDGES) if len(set(e)&first)==1]
    for e,other in [((0,2),(1,3)),((1,3),(0,2))]:
        column=M.col(EDGES.index(e))
        assert {divmod(i,4) for i,c in enumerate(column) if c}=={other,tuple(reversed(other))}
    for source,target in ((first,second),(second,first)):
        indices=[4*i+j for i in source for j in target]
        assert rank(M.extract(indices,mixed))==4
    for i in mixed:
        assert not any(M[4*a+b,i] for a,b in product(range(4),repeat=2) if (a in first)==(b in first))

    cubic=sp.zeros(48,64)
    for c,j,r in product(range(6),range(4),range(16)):
        cubic[4*c+j,4*r+j]=M[r,c]
        cubic[24+4*c+j,16*j+r]=M[r,c]
    assert rank(cubic)==44

    def sym(a,b,c,d):
        if a==b or c==d:
            return 0
        return gram[EDGES.index(tuple(sorted((a,b)))),EDGES.index(tuple(sorted((c,d))))]

    words={}
    for a,b,c,d in product(range(4),repeat=4):
        odd=sp.LeviCivita(a,b,c,d)*(roots[a]-roots[b]+roots[c]-roots[d])
        words[a,b,c,d]=red(sym(a,b,c,d)+sym(a,d,b,c)-sym(a,c,b,d)+odd)
    assert all(value==words[b,c,d,a] for (a,b,c,d),value in words.items())
    assert rank(sp.Matrix(4,64,lambda i,j:words[i,j//16,j//4%4,j%4]))==4
    flatten=sp.Matrix(16,16,lambda i,j:words[i//4,i%4,j//4,j%4])
    assert rank(flatten)==6 and rank(flatten.row_join(M))==6
    seen=set()
    for p in symmetry:
        scale=red(roots[p[1]]-roots[p[0]])
        new_z=red((roots[p[2]]-roots[p[0]])/scale)
        new_s=red(s/scale)
        assert new_z in (z,red(3-z))
        assert red(sp.prod(FAMILIES).subs(s,new_s))==0
        assert red(Z_NUM.subs(s,new_s)/Z_DEN.subs(s,new_s))==new_z
        seen.add((new_z,new_s))
    assert len(seen)==4


if __name__=='__main__':
    symmetry=all_points()
    for f in FAMILIES:
        regularity(f,symmetry)
    print("PASS: all eight centered paired-cycle points are PBW Koszul AS regular, in two graded isomorphism classes")
