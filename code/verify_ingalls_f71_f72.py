"""Exact identification and Koszul filtration for Ingalls 2612.06596v1, F71/F72.

Run with the as4 code directory on PYTHONPATH, or place beside
verify_semisimple_eighth_root_isolated_filtrations.py.
This checks all dual degrees: E_5=0 and generation imply E_n=0 for n>=5;
the nine displayed colon identities then certify Koszulity, not a finite
Hilbert-series heuristic. Sources: Ingalls v1 Appendix B; as4 isolated
order-eight presentations and their exact filtration verifier.
"""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_semisimple_eighth_root_isolated_filtrations import presentations, check_filtration

x = sp.Symbol('x')
K = sp.QQ.algebraic_field(sp.CRootOf(x**8+1,0))
rho = K.unit
zeta = rho**2

def matrix(rows):
    return DomainMatrix({i:{4*a+b:K.convert(c) for a,b,c in row}
                         for i,row in enumerate(rows)},(len(rows),16),K)

def polynomial(a):
    cs=K.convert(a).to_list()
    r=sp.Symbol('rho')
    return str(sum((sp.Rational(c.numerator,c.denominator)*r**(len(cs)-1-j)
                   for j,c in enumerate(cs)),sp.S.Zero))

F71=[[(0,0,1),(2,2,1),(3,1,-zeta)],
     [(0,2,1),(2,0,-zeta),(3,3,1)],
     [(0,3,1),(2,1,1)],
     [(1,1,1),(2,0,zeta**3+zeta),(3,3,-zeta**2)],
     [(1,2,1),(3,0,1)],
     [(1,3,1),(2,2,1-zeta**2),(3,1,zeta**3)]]
F72=[[(0,0,1),(2,2,-1),(3,1,zeta**2)],
     [(0,1,1),(2,3,1)],
     [(0,2,1),(2,0,-zeta**3),(3,3,1)],
     [(1,0,1),(3,2,-1)],
     [(1,1,1),(2,0,-zeta**3+zeta),(3,3,1)],
     [(1,3,1),(2,2,zeta**3+zeta),(3,1,zeta)]]
common=[(5,1,2,10),(10,8,1,5),(15,7,3,15)]
table_A=common+[(1,0,0,8),(8,0,3,1),(2,0,1,4),(4,0,2,2),(7,5,1,14),(14,10,2,7)]
table_B=common+[(1,0,0,2),(2,0,1,1),(4,0,2,8),(8,0,3,4),(7,5,1,11),(11,10,0,7)]
cases=[('F71','A',F71,3,(2,1,0,3),(K.one,K.one,zeta,K.one),table_A),
       ('F72','B',F72,7,(0,3,2,1),(K.one,rho,zeta**3,rho**7),table_B)]

for name,label,source,k,perm,scale,table in cases:
    target=presentations(zeta**k)[0 if label=='A' else 1]
    transported=[[(perm[a],perm[b],K.convert(c)*scale[a]*scale[b]) for a,b,c in row]
                 for row in target]
    S,T=matrix(source),matrix(transported)
    assert (S.rank(),T.rank(),S.vstack(T).rank())==(6,6,6)
    _, piv=S.rref()
    L=T.extract(range(6),piv).matmul(S.extract(range(6),piv).inv())
    assert L.matmul(S)==T
    assert L.det()!=K.zero
    def perm_mask(mask): return sum(1<<perm[j] for j in range(4) if mask & (1<<j))
    transported_table=[(perm_mask(m),perm_mask(b),perm[j],perm_mask(c)) for m,b,j,c in table]
    check_filtration(source,K,transported_table)
    print(name, 'equals as4 isolated',label,'u=zeta^'+str(k))
    print('generator permutation (1-based):',tuple(p+1 for p in perm))
    print('generator multipliers:',[polynomial(s) for s in scale])
    print('ranks source,target,stack: 6,6,6')
    print('T=L*S, exact invertible L:')
    for row in L.to_list(): print([polynomial(c) for c in row])
    print('det L:',polynomial(L.det()))
    print('colon table in source coordinates (m,b,j,c; j=0..3):',transported_table)
    print('PASS Hilbert dual [1,4,6,4,1,0], perfect pairings, all nine colons')
print('PASS both Ingalls F71 and F72 have Koszul Frobenius quadratic duals')
