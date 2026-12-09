from pathlib import Path
import time,json,sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=Path('work/3798_axis_bilinear_operator.py').read_text();s=s[:s.index('E,piv=A.rref()')];exec(compile(s,'bilinear_matrix_base','exec'));st=time.monotonic();vars=[x]+even;ctx=fmpq_mpoly_ctx.get(tuple(map(str,vars)));mat=[]
for row in M:
 out=[]
 for expr in row:
  n,d=S.cancel(expr).as_numer_denom();assert not any(d.has(v)for v in even);nn=fmpq_mpoly(str(S.expand(n)).replace('**','^'),ctx);dd=fmpq_mpoly(str(S.expand(d)).replace('**','^'),ctx);out.append((nn,dd))
 mat.append(out)
# Clear denominators by row, then use fraction-free Bareiss over the polynomial domain.
Apoly=[];rowdens=[]
for row in mat:
 den=ctx.constant(1)
 for n,d in row:den=den*d//den.gcd(d)
 rowdens.append(den);Apoly.append([n*(den//d)for n,d in row])
A=[row[:]for row in Apoly];prev=ctx.constant(1);sign=1
for k in range(5):
 choice=next(i for i in range(k,6)if A[i][k]);
 if choice!=k:A[k],A[choice]=A[choice],A[k];sign=-sign
 pivot=A[k][k]
 for i in range(k+1,6):
  for j in range(k+1,6):A[i][j]=(A[i][j]*pivot-A[i][k]*A[k][j])//prev
  A[i][k]=ctx.constant(0)
 prev=pivot
DET=sign*A[5][5];print('EXACT_BILINEAR_DETERMINANT',len(DET.to_dict()),'terms',time.monotonic()-st,flush=True);unit,fac=DET.factor();print('EXACT_BILINEAR_DET_FACTORS',[(len(p.to_dict()),e,str(p)[:150])for p,e in fac],time.monotonic()-st,flush=True)
Path('work/3799_axis_bilinear_determinant.json').write_text(json.dumps({'status':'EXACT_NECESSARY_QUADRIC_BILINEAR_DET_FACTOR_NOT_AS_EXHAUSTION','variables':list(map(str,vars)),'row_denominators':list(map(str,rowdens)),'determinant':str(DET),'unit':str(unit),'factors':[{'polynomial':str(p),'multiplicity':int(e)}for p,e in fac],'seconds':time.monotonic()-st},indent=2)+'\n')
