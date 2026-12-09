from pathlib import Path
import json,sys,time,itertools
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();lit=json.load(open('work/5702_simple_marked_conic_pencil.json'));rs,ts=S.symbols('r t');K=GaussianMultivariateFunctionField(rs,ts);fc=K.context;zero,one=K.zero,K.one;R,T=[K(v)for v in [rs,ts]];old=fmpq_mpoly_ctx.get(('r','t','l'));rr,tt=fc.gens()
def funpoly(p):return GaussianMultivariateFraction(K,p,fc.constant(0),fc.constant(1),False)
def pull(text):return funpoly(fmpq_mpoly(text,old).compose(rr,tt,fc.constant(0)))
A=[[[pull(v)for v in row]for row in mat]for mat in lit['source_conic_matrices']];lambdas=[]
for row in lit['factors']:
    if row['lambda_degree']!=1:continue
    q=fmpq_mpoly(row['factor'],old);aa=fc.from_dict({ex[:2]:c for ex,c in q.to_dict().items()if ex[2]==1});bb=fc.from_dict({ex[:2]:c for ex,c in q.to_dict().items()if ex[2]==0});lambdas.append(-funpoly(bb)/funpoly(aa))
assert len(lambdas)==3;vectors=[]
for lam in lambdas:
    M=[[lam*A[0][i][j]+A[1][i][j]for j in range(3)]for i in range(3)]
    for i,j in itertools.combinations(range(3),2):
        a,b=M[i],M[j];v=[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
        if any(v):break
    else:raise AssertionError('ZERO_KERNEL_VECTOR')
    assert all(not sum((M[i][j]*v[j]for j in range(3)),zero)for i in range(3));den=fc.constant(1)
    for x in v:den=(den//den.gcd(x.den))*x.den
    nums=[x.real*(den//x.den)for x in v];g=fc.constant(0)
    for x in nums:g=g.gcd(x)
    vectors.append([funpoly(x//g)for x in nums])
P=[[vectors[j][i]for j in range(3)]for i in range(3)];det=P[0][0]*(P[1][1]*P[2][2]-P[1][2]*P[2][1])-P[0][1]*(P[1][0]*P[2][2]-P[1][2]*P[2][0])+P[0][2]*(P[1][0]*P[2][1]-P[1][1]*P[2][0]);assert det
diags=[]
for M in A:
    N=[[sum((P[a][i]*M[a][b]*P[b][j]for a in range(3)for b in range(3)),zero)for j in range(3)]for i in range(3)];assert all(not N[i][j]for i in range(3)for j in range(3)if i!=j);diags.append([N[i][i]for i in range(3)])
assert all(diags[1][i]==-lambdas[i]*diags[0][i]for i in range(3));aa=diags[0];l=lambdas;ratios=[aa[2]*(l[1]-l[2])/(aa[0]*(l[0]-l[1])),aa[2]*(l[2]-l[0])/(aa[1]*(l[0]-l[1]))];assert aa[0]*ratios[0]+aa[1]*ratios[1]+aa[2]==zero and sum((diags[1][i]*([*ratios,one][i])for i in range(3)),zero)==zero
enc=lambda v:{'n':str(v.real),'d':str(v.den)};factor=lambda v:str(S.factor(K.to_sympy(v)));facts=[factor(v)for v in ratios]
for i,fact in enumerate(facts):print('EXACT_DIAGONAL_CONIC_SQUARE_RATIO',i,fact,flush=True)
report={'status':'PASS_EXACT_GENERIC_SIMPLE_MARKED_CONIC_SIMULTANEOUS_DIAGONALIZATION_NOT_GROWTH','lambda':list(map(enc,lambdas)),'coordinate_matrix':[[enc(v)for v in row]for row in P],'diagonal_quadrics':[[enc(v)for v in row]for row in diags],'square_ratios':list(map(enc,ratios)),'square_ratios_factored':facts,'coordinate_determinant':enc(det),'coordinate_determinant_factored':factor(det),'seconds':time.monotonic()-st};Path('work/5703_simple_marked_conic_diagonalization.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
