import sys,json,sympy as s,time
from itertools import combinations,product
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from exact_multivariate_hilbert import hilbert
D=reconstruct([Y[0]**2,Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2]]);reports=[];start=time.monotonic()
def model(name,indices,kind):
 ps=s.symbols(' '.join('q'+str(j)for j in indices));ps=(ps,)if len(indices)==1 else ps;K0=GaussianMultivariateFunctionField(*ps);K1=NativeQuadraticFunctionField(K0,2)
 if kind=='quartic':
  K=NativeQuadraticFunctionField(K1,2+K1.generator);U=NativeQuadraticFraction(K,K1.generator,K1.zero);V=K.generator;T=-2+U;x=(-1+V)/2;assert 4*x*x+4*x-T-3==0
 else:K=K1;T=-2+K.generator
 vv={j:K(p)for j,p in zip(indices,ps)};vv.update({7:K.one,17:T})
 if name=='v16one':vv.update({16:K.one,9:T*vv[5]})
 elif name=='v16zero_v15zero':vv[4]=2*vv[5]+(T+4)*vv[9]
 else:
  vv.update({15:K.one,11:-2*x-T-4,12:x});vv[1]=(T+4)*vv[3]/2+x*(T+2)-1;vv[4]=2*((T+2)*vv[5]+(T+3)*vv[9])/(4*x-T)
 coords=[vv.get(j,K.zero)for j in range(20)];C=[[K.zero for _ in range(12)]for _ in range(12)]
 for row,(a,b)in zip(D['kernel'].tolist(),combinations(range(12),2)):
  co=sum((K(r)*coords[j]for j,r in enumerate(row)if r),K.zero);C[a][b]=co;C[b][a]=-co
 # Verify every original bordered condition in the exact generic coefficient field.
 aug=[C[j][:6]+[K(int(j==k))for k in range(6)]for j in range(6)]
 for col in range(6):
  pivotrow=next(j for j in range(col,6)if aug[j][col]);aug[col],aug[pivotrow]=aug[pivotrow],aug[col];pp=aug[col][col];aug[col]=[z/pp for z in aug[col]]
  for j in range(6):
   if j!=col and aug[j][col]:
    co=aug[j][col];aug[j]=[a-co*b for a,b in zip(aug[j],aug[col])]
 BI=[r[6:]for r in aug];A=[[sum((C[j+6][ell]*BI[ell][k]for ell in range(6)),K.zero)for k in range(6)]for j in range(6)];bad=[]
 for j,k in product(range(6),repeat=2):
  if C[j+6][k+6]!=sum((A[j][ell]*C[ell][k+6]for ell in range(6)),K.zero):bad.append((j,k))
 print('MODEL',name,'SCHUR_BAD',bad,'secs',time.monotonic()-start,flush=True)
 Z=D['frame'];R=[[sum((K(Z[row,j])*C[j][col]for j in range(12)if Z[row,j]),K.zero)for col in range(6)]for row in range(16)];rels=[[(a,b,R[4*a+b][col])for a,b in product(range(4),repeat=2)if R[4*a+b][col]]for col in range(6)];dims,stages=hilbert(rels,K,3);print('GENERIC',name,dims,'secs',time.monotonic()-start,flush=True);reports.append({'model':name,'parameters':list(map(str,ps)),'schur_bad':bad,'dimensions':dims,'stages':stages});Path('work/1701_Q01_three_generic_growth_report.json').write_text(json.dumps(reports,indent=2)+'\n')
model('v16one',(0,2,3,5,8),'quadratic')
model('v16zero_v15zero',(0,1,2,3,5,8,9),'quadratic')
model('v16zero_v15one',(0,2,3,5,9),'quartic')
