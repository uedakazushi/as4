from pathlib import Path
import json,time,sys
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();d=json.load(open('work/5967_eight_ratio_kernel_and_binary_gcd.json'));pencil=json.load(open('work/5966_eight_one_flag_pencil.json'));ctx=fmpq_mpoly_ctx.get(('k','tau','u'));R=fmpq_mpoly(d['row_rank_six_minor_gcd'],ctx);c,fac=R.factor();out=[]
for f,e in fac:
 du=max(int(ex[2])for ex in f.monoms());row={'factor':str(f),'multiplicity':e,'u_degree':du};out.append(row)
 if du:print('EIGHT_EXCEPTION_FACTOR',row,flush=True)
print('GENERIC_KERNEL_M0_M1_ZERO',all(p=='0'for row in d['kernel_polynomial_columns']for p in row[:2]),flush=True)
ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);pc=F.context;z,o=F.zero,F.one
E=[]
for rr in pencil['matrix_E6x8']:
 row=[]
 for text in rr:
  p=fmpq_mpoly(text,ctx);q=pc.from_dict({ex[:2]:co for ex,co in p.to_dict().items()if ex[2]==1});row.append(GaussianMultivariateFraction(F,q,pc.constant(0),pc.constant(1),False))
 E.append(row)
pv=[];i=0
for col in range(8):
 hit=next((j for j in range(i,6)if E[j][col]),None)
 if hit is None:continue
 E[i],E[hit]=E[hit],E[i];dd=E[i][col];E[i]=[x/dd for x in E[i]]
 for j in range(6):
  if j!=i and E[j][col]:cc=E[j][col];E[j]=[x-cc*y for x,y in zip(E[j],E[i])]
 pv.append(col);i+=1
 if i==6:break
free=[j for j in range(8)if j not in pv];m0_in_rowspace=0 in pv and all(not E[pv.index(0)][j]for j in free);m1_in_rowspace=1 in pv and all(not E[pv.index(1)][j]for j in free);report={'status':'EXACT_EXCEPTION_FACTOR_AND_INFINITY_AUDIT_ONLY','factors':out,'generic_kernel_m0_m1_zero':all(p=='0'for row in d['kernel_polynomial_columns']for p in row[:2]),'u_infinity_rank':i,'infinity_m0_forced_zero':m0_in_rowspace,'infinity_m1_forced_zero':m1_in_rowspace,'infinity_rref_pivots':pv,'infinity_free':free,'seconds':time.monotonic()-st};Path('work/5968_eight_ratio_exception_factors.json').write_text(json.dumps(report,indent=2)+'\n');print('EIGHT_INFINITY',i,m0_in_rowspace,m1_in_rowspace,'SEC',time.monotonic()-st,flush=True)
