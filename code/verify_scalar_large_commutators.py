"""Exact scalar-Nakayama recognition with at least five commutator relations."""
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
import json
import sympy as sp

WORDS = list(product(range(4), repeat=4)); INDEX = {w:i for i,w in enumerate(WORDS)}
PAIRS = list(combinations(range(4), 2)); SYM_PAIRS = list(combinations_with_replacement(range(4), 2))


def pair(i,j,sign):
    v=sp.zeros(16,1);v[4*i+j]=1
    if i!=j:v[4*j+i]=sign
    return v

S = [pair(i,j,1) for i,j in SYM_PAIRS]
K = [pair(i,j,-1) for i,j in PAIRS]


def product_basis(skew=False):
    out=[]
    for i,j in (combinations(range(6),2) if skew else combinations_with_replacement(range(6),2)):
        v=sp.kronecker_product(K[i],K[j])
        if i!=j:v+=(-1 if skew else 1)*sp.kronecker_product(K[j],K[i])
        out.append(v)
    return sp.Matrix.hstack(*out)


def cyclic(vector,lam):
    return sp.Matrix([vector[INDEX[word[-1:]+word[:-1]]]+lam*vector[INDEX[word]] for word in WORDS])


def certificate(matrix):
    columns=list(matrix.rref()[1]);rows=list(matrix[:,columns].T.rref()[1])
    determinant=sp.factor(matrix[rows,columns].det())
    assert determinant!=0
    return {'rank':len(columns),'minor_rows':rows,'minor_columns':columns,'minor':str(determinant)}


def volume():
    v=sp.zeros(256,1)
    for sigma in permutations(range(4)):
        v[INDEX[sigma]]=(-1)**sum(sigma[i]>sigma[j] for i in range(4) for j in range(i+1,4))
    return v


def main():
    root=Path(__file__).resolve().parents[1];vol=volume();symmetric_C=product_basis();skew_C=product_basis(True)
    reports=[]
    for lam in [1,-1,sp.I,-sp.I]:
        is_skew=lam in [sp.I,-sp.I];C=skew_C if is_skew else symmetric_C
        for rank,omega in [(2,K[0]),(4,K[0]+K[-1])]:
            mixed=sp.Matrix.hstack(*[sp.kronecker_product(q,omega)+(-1 if is_skew else 1)*sp.kronecker_product(omega,q) for q in S])
            basis=mixed.row_join(C)
            matrix=sp.Matrix.hstack(*[cyclic(basis[:,j],lam) for j in range(basis.cols)])
            ns=matrix.nullspace();expected=4 if lam==1 and rank==2 else 1 if lam==1 else 0
            assert len(ns)==expected
            if lam==1:
                kernel=sp.Matrix.hstack(*ns);image=basis*kernel
                target=sp.Matrix.hstack(*(list(mixed[:,j] for j in [0,1,4])+[vol])) if rank==2 else vol
                assert image.row_join(target).rank()==expected
            reports.append({'lambda':str(lam),'bivector_rank':rank,'nullity':len(ns),
                            'rank_certificate':certificate(matrix),'kernel_coordinates':[list(map(str,v)) for v in ns]})
    minus_reports=[]
    for rank in range(1,5):
        q=sum((pair(i,i,1) for i in range(rank)),sp.zeros(16,1))
        mixed=sp.Matrix.hstack(*[sp.kronecker_product(q,o)+sp.kronecker_product(o,q) for o in K])
        basis=mixed.row_join(symmetric_C)
        matrix=sp.Matrix.hstack(*[cyclic(basis[:,j],-1) for j in range(basis.cols)])
        constant=sp.kronecker_product(q,q)
        answer=constant-sum((sp.kronecker_product(K[j],K[j]) for j,(a,b) in enumerate(PAIRS) if b<rank),sp.zeros(256,1))
        assert cyclic(answer,-1)==sp.zeros(256,1)
        assert matrix.rank()==27
        flat_rank=sp.Matrix(16,16,list(answer)).rank()
        assert flat_rank==1+rank*(rank-1)//2 and flat_rank!=6
        minus_reports.append({'quadratic_rank':rank,'unique_solution':'omega=0, C=-sum_{i<j<rank} a_ij tensor a_ij',
                              'flattening_rank':flat_rank,'uniqueness_certificate':certificate(matrix)})
    U,V,W=sp.symbols('U V W');q=U*S[0]+V*S[1]/2+W*S[4]
    w=vol-sp.kronecker_product(q,K[0])-sp.kronecker_product(K[0],q)
    assert cyclic(w,1)==sp.zeros(256,1)
    R=sp.Matrix.hstack(*K[:-1],K[-1]-q)
    F=sp.Matrix(16,16,list(w));ids=[4*i+j for i,j in PAIRS]
    assert (F-R*R[ids,:].inv()*F[ids,:]).applyfunc(sp.expand)==sp.zeros(16)
    determinant=sp.factor(F[ids,ids].det());assert determinant in [1,-1]
    # Aut covariance on the actual five commuting relations and final bracket.
    ll=sp.symbols('l:4');mm=sp.symbols('m:4');hh=sp.symbols('h:4')
    L=sp.Matrix(2,2,ll);M=sp.Matrix(2,2,mm);H=sp.Matrix(2,2,hh)
    P=L.row_join(H).col_join(sp.zeros(2).row_join(M))
    z0,z1=sp.symbols('b c');Q=U*z0*z0+V*z0*z1+W*z1*z1
    transformedQ=sp.expand(Q.subs({z0:ll[0]*z0+ll[2]*z1,z1:ll[1]*z0+ll[3]*z1},simultaneous=True))
    expected=sp.Poly(M.det()*Q-transformedQ,z0,z1)
    transformed=sp.kronecker_product(P,P)*R
    # In the quotient all pairs commute except v*u=u*v-Q.
    def normal(v):
        out={}
        for i,j in product(range(4),repeat=2):
            out[tuple(sorted((i,j)))]=out.get(tuple(sorted((i,j))),0)+v[4*i+j]
        out[(0,0)]-=U*v[14];out[(0,1)]-=V*v[14];out[(1,1)]-=W*v[14]
        return {key:sp.expand(value) for key,value in out.items()}
    for j in range(5):assert all(v==0 for v in normal(transformed[:,j]).values())
    actual=normal(transformed[:,5])
    for i,j in SYM_PAIRS:
        target=expected.coeff_monomial(z0**(2-(i+j))*z1**(i+j)) if j<2 else 0
        assert sp.expand(actual[i,j]-target)==0
    report={'status':'PASS','scope':'All scalar-Nakayama targets with dim(R intersect wedge^2 V)>=5.',
            'mixed_tensor_linear_kernels':reports,'minus_one_rank_obstruction':minus_reports,
            'CY_relations':'b,c central; [u,v]=U b^2+V bc+W c^2',
            'CY_flattening_minor_indices':ids,'CY_flattening_minor':str(determinant),
            'full_Aut_covariance':'Q(L^T z)=det(M) Q(z), H arbitrary, det(L)det(M)!=0.',
            'normal_forms':['Q=0','Q=b^2','Q=bc'],
            'limitations':['Independent audit pending.','General scalar layers with fewer commutator relations remain.','No global domain/PBW hypothesis is used.']}
    (root/'certificates/scalar_large_commutators_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all four scalar eigenvalues, every bivector/quadric rank, three normal forms and full Aut covariance')


if __name__=='__main__':main()
