"""Complete the fixed U1 projection using strict reductions and uniform conic bounds."""
import argparse
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_quarter_finite_three_simple_lambda1_reduction import D,reports,rank_reports
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import quotient

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--sympy-rref', action='store_true', help='Use the original dense rational RREF.')
dense_rref = parser.parse_args().sympy_rref

ROOT=Path(__file__).resolve().parents[1]
weights=s.Matrix.hstack(*[s.Matrix(D['weights'][j])for j in(12,14,3)]);assert weights.det()==16
conic_reports=[]
for normalized_z in(0,1):
    r,t=s.symbols('r t');K=s.QQ_I.frac_field(r,t);rr,tt=map(K.from_sympy,(r,t));ii=K.from_sympy(s.I)
    u=ii*(1-rr*rr)/(1+rr*rr);y=2*ii*rr/(1+rr*rr);B=y-u;m=tt*(2*u*B-1)/2;x=B-2*m;n=tt*u*u+tt*u*y+tt/2-(u+y)/2
    values={0:-K.one/2,1:-K.one/2,2:u,3:K.convert(normalized_z),4:tt,5:2*n,7:m,8:x,9:tt,12:K.one,13:n,14:K.one}
    C=[[K.zero]*12 for _ in range(12)]
    for j,(a,b)in enumerate(combinations(range(12),2)):
        co=sum((K.from_sympy(D['kernel'][j,k])*values.get(k,K.zero)for k in range(15)),K.zero);C[a][b]=co;C[b][a]=-co
    CD=DomainMatrix(C,(12,12),K);R=(DomainMatrix.from_Matrix(D['frame']).convert_to(K)*CD.extract(list(range(12)),list(range(6)))).to_list();matrix=[]
    for side in(0,1):
        for j in range(6):
            for aa in range(4):
                row=[K.zero]*64
                for bb,cc in product(range(4),repeat=2):
                    co=R[4*bb+cc][j]
                    if co:
                        word=(aa,bb,cc)if side==0 else(bb,cc,aa);row[16*word[0]+4*word[1]+word[2]]=co
                matrix.append(row)
    if dense_rref:
        M=DomainMatrix(matrix,(48,64),K);ech,piv=M.rref();assert len(piv)==43
        A=M.extract(list(range(48)),list(piv));BB=ech.extract(list(range(43)),list(range(64)));assert(M-A*BB).is_zero_matrix
    else:
        native = GaussianMultivariateFunctionField(r, t)
        sparse = {
            j: {k: native.from_fraction_field(K, value) for k, value in enumerate(row) if value}
            for j, row in enumerate(matrix)
        }
        # quotient checks M*N=0 and N[free,:]=I. Thus the free columns of M
        # are exactly -M[:,pivots]*N[pivots,:], including at the symbolic level.
        _, free, pivots = quotient(sparse, 64, native)
        assert len(pivots) == 43 and len(free) == 21
    conic_reports.append({'normalized_v3':normalized_z,'field':'QQ(i)(r,t)','cubic_rank_upper_bound':43,'full_factorization_checked':True,'missing_conic_point':'u=-i,y=0 has P=0,excluded'})
    print('CONIC_UNIFORM_RANK43_PASS',normalized_z,flush=True)
# Exact inverse to the W family on the sole surviving core.
m,x=s.symbols('m x');u=(m*x-2*m-x-2)/2
q=(x+2*s.I)/(x-2*s.I);pq=(1+s.I*m)/(m+s.I);p=s.cancel(pq/q);scale=(m+s.I)*(x+2*s.I)/4
assert s.cancel(p-1-2*(s.I-1)*u/((m+s.I)*(x+2*s.I)))==0
expected={2:(-1-s.I)*(p-1),5:-s.I*(q-1)*(p*q-s.I)/q,7:-(q-1)*(p*q+s.I)/(2*q),8:(q+1)*(p*q-s.I)/q,13:-s.I*(q-1)*(p*q-s.I)/(2*q)}
values={2:u,5:2,7:m,8:x,13:1}
assert all(s.cancel(scale*expected.get(j,0)-values.get(j,0))==0 for j in range(15))
# Reconstruct W's actual relation top and compare its exact kernel coordinates.
pp,qq=s.symbols('p q',nonzero=True);R=s.zeros(16,6)
data=[{(1,0):1,(0,1):-pp,(3,3):pp-1},{(2,0):1,(0,2):-qq},{(2,1):1,(1,2):1/qq},{(3,0):1,(0,3):-s.I/(pp*qq)},{(3,1):1,(1,3):s.I*pp*qq},{(3,2):1,(2,3):s.I}]
for j,rel in enumerate(data):
    for(a,b),co in rel.items():R[4*a+b,j]=co
S=s.zeros(6)
for a,b,co in((0,5,1),(1,4,1/qq),(2,3,pp*qq)):S[a,b]=co;S[b,a]=-co
Z=D['frame'];rows=Z.T.rref()[1];T=Z[list(rows),:].inv()*R[list(rows),:];assert(Z*T-R).applyfunc(s.cancel)==s.zeros(16,6);C=T*S*T.T
actual={2:(-1-s.I)*(pp-1),5:-s.I*(qq-1)*(pp*qq-s.I)/qq,7:-(qq-1)*(pp*qq+s.I)/(2*qq),8:(qq+1)*(pp*qq-s.I)/qq,13:-s.I*(qq-1)*(pp*qq-s.I)/(2*qq)}
assert all(s.cancel(C[a,b]-actual.get(j,0))==0 for j,(a,b)in enumerate(D['free_pairs']))
assert s.cancel(actual[7]**2+actual[13]**2-s.I*pp*(qq-1)**2/qq)==0
assert s.cancel(actual[8]**2+4*actual[13]**2-4*(pp*qq-s.I)**2/qq)==0
certificate={'status':'PASS','scope':'Full scalar +/-iI,c0 classification for projection U=<ab-d²,ac,bc,ad,bd,cd>. Other length-three projections remain open.','strict_necessary_replays':reports,'earlier_uniform_growth_bounds':rank_reports,'complete_conic_bounds':conic_reports,'survivors':'Exactly W_(p,q),pq(p-1)(q²-1)(pq-i) nonzero.','inverse_q':'(x+2i)/(x-2i)','inverse_pq':'(1+im)/(m+i)','isomorphisms':'identity or (p,q)->(1/p,-1/q),Aut generic Gm³;at(-1,i) Gm³ semidirect C2,by the uniform-family theorem.','limitations':['Existence and full isomorphism/Aut use the separately proved quantum-Weyl family theorem.','Independent audit and novelty search pending;global classification incomplete.']}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda1_complete_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS: complete finite-three simple lambda-support-one classification')
