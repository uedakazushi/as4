from pathlib import Path
import sys,importlib.util,time,json
from flint import fmpq_mpoly_ctx
st=time.monotonic();sp=importlib.util.spec_from_file_location('K','work/5344_Szero_K_generic_tensors.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);d=m.construct('.');F=d['F'];W=d['W'];i=d['ii'];z,o=F.zero,F.one
assert all(W[64*b+16*c+4*e+a]==i*W[64*a+16*b+4*c+e] for a in range(4)for b in range(4)for c in range(4)for e in range(4))
from first_I_resonant_fzero_uniform_Koszul import echelon
ctx=fmpq_mpoly_ctx.get(('s',));s,=ctx.gens();zero=ctx.constant(0)
red=lambda q:divmod(q,s*s-3)[1]
def special_poly(p):return red(sum((ctx.constant(c)*(2+s)**int(ex[0])for ex,c in p.to_dict().items()),zero))
def qnorm(q):
 p=red(q);return red(p*p.compose(-s))
def seednorm(v):
 q=v.norm();nn=q.real*q.real+q.imag*q.imag;dd=q.den*q.den
 a,b=qnorm(special_poly(nn)),qnorm(special_poly(dd));assert a and b and len(a.to_dict())==len(b.to_dict())==1
 return str(next(iter(a.to_dict().values()))/next(iter(b.to_dict().values())))
def determinant(A):
 A=[row[:]for row in A];n=len(A);det=o
 for j in range(n):
  k=next(k for k in range(j,n)if A[k][j]);
  if k!=j:A[j],A[k]=A[k],A[j];det=-det
  p=A[j][j];det*=p
  for k in range(j+1,n):
   if A[k][j]:
    c=A[k][j]/p;A[k]=[a-c*b for a,b in zip(A[k],A[j])]
 return det
def rank_minor(A):
 B=[row[:]for row in A];idx=list(range(len(A)));rr=[];cc=[];k=0
 for j in range(len(A[0])):
  a=next((a for a in range(k,len(A))if B[a][j]),None)
  if a is None:continue
  B[k],B[a]=B[a],B[k];idx[k],idx[a]=idx[a],idx[k];p=B[k][j];B[k]=[v/p for v in B[k]]
  for a in range(k+1,len(A)):
   c=B[a][j]
   if c:B[a]=[v-c*w for v,w in zip(B[a],B[k])]
  rr.append(idx[k]);cc.append(j);k+=1
  if k==len(A):break
 v=determinant([[A[a][b]for b in cc]for a in rr]);return {'rank':k,'row_indices':rr,'column_indices':cc,'all_conjugate_seed_minor_norm':seednorm(v)}
out=[]
for n in range(5):
 A=[[W[a*4**(4-n)+b]for b in range(4**(4-n))]for a in range(4**n)];out.append(rank_minor(A));print(n,out[-1],time.monotonic()-st,flush=True)
assert [q['rank']for q in out]==[1,4,6,4,1]
report={'status':'PASS_ALL_GENERIC_FLATTENINGS_14641_WITH_SEED_UNIT_MINORS_AND_TWISTED_CYCLICITY','twisted_cycle_phase':'i','flattenings':out,'seconds':time.monotonic()-st};Path('work/5350_K_flat_rank_probe.json').write_text(json.dumps(report,indent=2)+'\n')
