"""A necessary apolar-rank condition and a characteristic-zero non-Koszul exception."""
from pathlib import Path
from itertools import product
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_biform import coefficient_matrices,quadrics
from verify_cy_rankthree_column_two import hankel
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_frobenius_nonkoszul_q212 import full_relations


def third_catalecticant(matrices):
    coeff=[[m[i,j] for m in matrices] for i,j in [(0,0),(0,1),(1,1)]]
    return sp.Matrix([row for f in coeff for row in [f[:4],f[1:]]])


def main():
    root=Path(__file__).resolve().parents[1];a,b,c,d=Y
    f=list(sp.symbols('f:5'));h=list(sp.symbols('h:5'));g=list(sp.symbols('g:5'));M=[sp.Matrix([[x,y],[y,z]]) for x,y,z in zip(f,h,g)]
    q=quadrics(M);r=sp.Matrix(sp.symbols('r:3'));u,v=sp.symbols('u v');D=sp.Matrix([[-v,u,0],[0,-v,u]])
    cubic=sp.Matrix([-v*r[0],u*r[0]-v*r[1],u*r[1]-v*r[2],u*r[2]])
    assert sp.expand(third_catalecticant(M)*cubic-sp.Matrix.vstack(*[D*hankel(x)*r for x in [f,h,g]]))==sp.zeros(6,1)
    fr,hr,gr=[hankel(x)*r for x in [f,h,g]]
    expression=fr[0]*a*a+2*fr[1]*a*c+fr[2]*c*c+2*hr[0]*a*b+2*hr[1]*(a*d+b*c)+2*hr[2]*c*d+gr[0]*b*b+2*gr[1]*b*d+gr[2]*d*d
    assert sp.expand(expression-r[0]*q[0]-r[1]*q[2]-r[2]*q[1])==0
    # An explicit full-column-rank example; no finite-field inference is used.
    values=[1,1,1,1,1,0,1,1,1,0,1,0,0,1,0];M=coefficient_matrices(values);q=quadrics(M)
    coeff=sp.Matrix([[m[i,j] for m in M] for i,j in [(0,0),(0,1),(1,1)]])
    assert coeff.rank()==3;T=third_catalecticant(M);minor=T[[0,1,2,4],:];assert minor.det()==1
    omega=[K[0],K[5],K[2]-K[3]];qt=[tensor_quad(x) for x in q];A=sp.Matrix.hstack(*omega,*qt);assert A.rank()==6
    top=sum((sp.kronecker_product(x,o)+sp.kronecker_product(o,x) for x,o in zip(qt,omega)),sp.zeros(256,1))
    assert cyclic(top,1)==sp.zeros(256,1)
    assert [sp.Matrix(4**i,4**(4-i),list(top)).rank() for i in [1,2,3]]==[4,6,4]
    E=sp.Matrix.hstack(*A.T.nullspace());assert E.rank()==10 and A.T*E==sp.zeros(6,10)
    bases={0:[()],1:[(i,) for i in range(4)]};coords={};reports=[];edims=[1,4]
    for n in range(2,6):
        matrix,words=full_relations(E,n);echelon,pivots=matrix.rref(method='GJ');rows=echelon.to_dod()
        free=[j for j in range(4**n) if j not in pivots];indices={j:i for i,j in enumerate(free)}
        coordinate={words[j]:{i:sp.QQ.one} for i,j in enumerate(free)}
        for i,j in enumerate(pivots):coordinate[words[j]]={indices[k]:-x for k,x in rows[i].items() if k in indices and x}
        C=DomainMatrix({i:coordinate[w] for i,w in enumerate(words) if coordinate[w]},(4**n,len(free)),sp.QQ)
        assert (matrix*C).is_zero_matrix
        bases[n]=[words[j] for j in free];coords[n]=coordinate;edims.append(len(free))
        reports.append({'degree':n,'shape':list(matrix.shape),'rank':len(pivots),'free_words':[list(w) for w in bases[n]],'pivot_columns':list(pivots)})
    assert edims==[1,4,6,4,1,0]
    pairings=[]
    for n in range(1,4):
        B=sp.Matrix([[sp.QQ.to_sympy(coords[4][x+y].get(0,sp.QQ.zero)) for y in bases[4-n]] for x in bases[n]])
        reverse=sp.Matrix([[sp.QQ.to_sympy(coords[4][y+x].get(0,sp.QQ.zero)) for x in bases[n]] for y in bases[4-n]])
        assert B.det()!=0 and B==(-1)**n*reverse.T
        pairings.append({'degrees':[n,4-n],'matrix':[[str(x) for x in row] for row in B.tolist()],'determinant':str(B.det())})
    adims=[1,4];aranks=[]
    for n in range(2,6):
        matrix,_=full_relations(A,n);_,pivots=matrix.rref(method='GJ');adims.append(4**n-len(pivots));aranks.append({'degree':n,'shape':list(matrix.shape),'rank':len(pivots)})
    assert adims==[1,4,10,20,35,57]
    report={'status':'PASS','scope':'Full third-catalecticant rank is necessary for regularity of the rank-three CY locus but not sufficient, even with a Frobenius dual of Hilbert series(1+t)^4.',
            'universal_obstruction':'Rank(T)<4 iff U contains a nonzero quadratic relation on some commuting plane L_(u:v), assuming dim(U)=3. Factorization gives a square or a two-cycle, hence infinite global dimension.',
            'parameters':values,'coefficient_matrices':[[[int(x) for x in row] for row in m.tolist()] for m in M],
            'quadrics':[str(x) for x in q],'column_rank':3,'catalecticant':T.tolist(),'minor_rows':[0,1,2,4],'minor_determinant':1,
            'flattening_ranks':[4,6,4],'A_relations_columns':[[str(x) for x in A[:,j]] for j in range(6)],
            'E_relations_columns':[[str(x) for x in E[:,j]] for j in range(10)],
            'E_full_relation_reports':reports,'E_dimensions':edims,'Frobenius_pairings':pairings,
            'A_full_relation_ranks':aranks,'A_dimensions':adims,
            'nonkoszul':'If E or A were Koszul, duality would force dim A5=56, contradicting the exact full matrix rank967 giving57.',
            'limitations':['Does not decide regularity on the full-rank locus.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_apolar_obstruction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n')
    print('PASS: universal apolar identity, full-rank counterexample, Frobenius dual14641, exact A5=57 (full rank967)')


if __name__=='__main__':main()
