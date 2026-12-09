from pathlib import Path
import time,json,itertools,functools
s=Path('work/3983_fractionfree_source_check.py').read_text();s=s[:s.index('for j in indices:')];exec(compile(s,'fractionfree_reduced_input','exec'));start=time.monotonic();ns={};code=Path('work/3962_rebuild_compact_sources.py').read_text();code=code[:code.index('@functools.cache')];exec(compile(code,'fresh_original_C','exec'),ns);CC=[[K.constant(0)]*12 for _ in range(12)]
for i in range(12):
 for j in range(i+1,12):
  zz=K.constant(0)
  for e,c in ns['C'][i][j].to_dict().items():
   ix=[l for l in range(9)if e[free[l]]];assert len(ix)==1 and e[free[ix[0]]]==1 and sum(e[:12])==1
   coeff=K.from_dict({(0,)+tuple(int(n)for n in e[12:]):c});zz+=coeff*NN[ix[0]]
  CC[i][j]=zz;CC[j][i]=-zz
print('STRUCTURED_C_READY',max(len(a)for row in CC for a in row),time.monotonic()-start,flush=True)
@functools.cache
def pf(ix):
 if not ix:return K.constant(1)
 if len(ix)==2:return CC[ix[0]][ix[1]]
 z=sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.constant(0))
 if len(ix)>=6:print('STRUCTURED_PARTIAL',len(ix),ix,'terms',len(z),'seconds',time.monotonic()-start,flush=True)
 return z
sel=json.loads(Path('work/3944_compact_global_cost.json').read_text())['selected_Pf_indices'];ix=list(itertools.combinations(range(12),8))[sel[0]];print('STRUCTURED_TARGET',ix,flush=True);z=pf(ix);q,r=divmod(z,F);assert not r;print('STRUCTURED_EXACT_QQ_PF_IDENTITY_PASS',ix,'quotterms',len(q),'seconds',time.monotonic()-start,flush=True)
