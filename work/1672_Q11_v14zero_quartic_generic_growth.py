import sys,json,sympy as s,time
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from exact_multivariate_hilbert import hilbert
start=time.monotonic();D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[3],Y[1]*Y[2]-Y[0]**2]);q0,q5,q8,q10,q11=s.symbols('q0 q5 q8 q10 q11');K0=GaussianMultivariateFunctionField(q0,q5,q8,q10,q11);K1=NativeQuadraticFunctionField(K0,2);K=NativeQuadraticFunctionField(K1,4-2*K1.generator);u=NativeQuadraticFraction(K,K1.generator,K1.zero);v=K.generator;t=(-2+u+v)/2;k=(-2+u-v)/2;assert 2*t*k+t+k+1==0 and t*t+k*k+3*t+3*k+1==0;assert 4*t**4+16*t**3+12*t*t-1==0;y=(34*k*k+13*t+129*k+85)/8;x=(22*y-6*t-2*k-17)/17;P=(1+t)*(x-2*y)*(k+t);assert P==1,P
Q0,Q5,Q8,Q10,Q11=[K(q)for q in(q0,q5,q8,q10,q11)];coords=[Q0,K.zero,-2-2*t,2*(t+k+1)*Q8+(t-k)*Q10,x,Q5,t,y,Q8,K.zero,Q10,Q11,K.zero,K.zero,K.zero,K.zero,k];C=[[K.zero for _ in range(12)]for _ in range(12)]
for row,(a,b)in zip(D['kernel'].tolist(),combinations(range(12),2)):
 co=sum((K(r)*coords[j]for j,r in enumerate(row)if r),K.zero);C[a][b]=co;C[b][a]=-co
aug=[C[i][:6]+[K(int(i==j))for j in range(6)]for i in range(6)]
for j in range(6):
 p=next(i for i in range(j,6)if aug[i][j]);aug[j],aug[p]=aug[p],aug[j];pivot=aug[j][j];aug[j]=[a/pivot for a in aug[j]]
 for i in range(6):
  if i!=j and aug[i][j]:
   co=aug[i][j];aug[i]=[a-co*b for a,b in zip(aug[i],aug[j])]
BI=[r[6:]for r in aug];A=[[sum((C[i+6][j]*BI[j][h]for j in range(6)),K.zero)for h in range(6)]for i in range(6)]
for i,j in product(range(6),repeat=2):assert C[i+6][j+6]-sum((A[i][h]*C[h][j+6]for h in range(6)),K.zero)==0,(i,j)
print('ALL_SCHUR_ZERO_OVER_EXACT_QUARTIC_FIELD','seconds',time.monotonic()-start,flush=True)
Z=D['frame'];R=[[sum((K(Z[i,j])*C[j][h]for j in range(12)if Z[i,j]),K.zero)for h in range(6)]for i in range(16)];rels=[[(a,b,R[4*a+b][j])for a,b in product(range(4),repeat=2)if R[4*a+b][j]]for j in range(6)];dims,stages=hilbert(rels,K,3);print('GENERIC_ALL_FOUR_EMBEDDINGS',dims,'seconds',time.monotonic()-start,flush=True);Path('work/1672_Q11_v14zero_quartic_generic_growth_report.json').write_text(json.dumps({'dimensions':dims,'stages':stages,'field':'QQ(i)(q0,q5,q8,q10,q11)[u,v]/(u²-2,v²-4+2u)','t':'(-2+u+v)/2','k':'(-2+u-v)/2','minimal_polynomial_t':'4t^4+16t^3+12t²-1','PSS':1,'full_Schur_zero':True,'scope':'All four embeddings of a genuine quartic number field, not numerical samples.'},indent=2)+'\n')
