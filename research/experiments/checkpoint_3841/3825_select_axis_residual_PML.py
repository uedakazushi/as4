from pathlib import Path
import time,struct,json,itertools
from flint import nmod_mat,ctx
ctx.threads=3;st=time.monotonic();raw=memoryview(Path('work/3824_axis_FFT_unit_state.bin').read_bytes());pos=0

def get(fmt):
 global pos
 v=struct.unpack_from(fmt,raw,pos);pos+=struct.calcsize(fmt);return v
magic,p,ns,nt=get('<IIII');assert magic==0x4153344D and p==998244353 and nt==3;cols=[];keys=[];rowkeys=set()
for _ in range(ns+nt):
 key,n=get('<II');d={};keys.append(key)
 for _ in range(n):
  row,k=get('<QI');pp={}
  for _ in range(k):
   e,c=get('<II');assert e<256;pp[e]=c
  d[row]=pp;rowkeys.add(row)
 cols.append(d)
assert pos==len(raw);rows=sorted(rowkeys);ri={r:j for j,r in enumerate(rows)};del raw
order=sorted(range(ns),key=lambda i:(max((max(v)for v in cols[i].values()),default=0),sum(len(v)for v in cols[i].values()),len(cols[i]),keys[i]));M=nmod_mat(len(rows),ns,p)
for new,j in enumerate(order):
 for r,pp in cols[j].items():M[ri[r],new]=sum(c*pow(2,e,p)for e,c in pp.items())%p
E,rank=M.rref();basis=[]
for k in range(rank):basis.append(order[next(j for j in range(ns)if E[k,j])])
del M,E
keep=basis+[j for j in order if j not in set(basis)][:384];nskeep=len(keep);selected=keep+list(range(ns,ns+nt));B=nmod_mat(len(basis),len(rows),p)
for i,j in enumerate(basis):
 for r,pp in cols[j].items():B[i,ri[r]]=sum(c*pow(2,e,p)for e,c in pp.items())%p
EB,rankB=B.rref();assert rankB==rank;core=[next(j for j in range(len(rows))if EB[i,j])for i in range(rank)];del B,EB;print('AXIS_RESIDUAL_SELECTED',ns,len(rows),'rank',rank,'kept',nskeep,'core',len(core),'seconds',time.monotonic()-st,flush=True)
for full in[False,True]:
 selectedrows=rows if full else[rows[j]for j in core];lookup={r:j for j,r in enumerate(selectedrows)};entries=sum(sum(r in lookup for r in cols[i])for i in selected);path=Path('work/3825_axis_selected_'+('full'if full else'core')+'.coo')
 with path.open('w')as f:
  f.write(f'{p} {len(selected)} {len(selectedrows)} {entries}\n')
  for new,i in enumerate(selected):
   for r,pp in cols[i].items():
    if r not in lookup:continue
    deg=max(pp);f.write(f'{new} {lookup[r]} {deg+1} '+' '.join(str(pp.get(e,0))for e in range(deg+1))+'\n')
 print('EXPORTED_SELECTED_PML',full,path.stat().st_size,flush=True)
Path('work/3825_axis_selected_profile.json').write_text(json.dumps({'status':'GF_NUMERIC_BASIS_SELECTION_ONLY','prime':p,'rank_at_x2':rank,'original_residual_source_count':ns,'monomial_count':len(rows),'kept_source_count':nskeep,'source_keys':[keys[j]for j in keep],'core_row_keys':[rows[j]for j in core],'all_row_keys':rows,'target_source_keys':keys[ns:],'seconds':time.monotonic()-st},indent=2)+'\n')
