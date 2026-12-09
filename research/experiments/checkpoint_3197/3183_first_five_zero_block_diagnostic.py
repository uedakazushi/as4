from pathlib import Path
prefix=Path('work/3172_fraction_free_generic_planes.py').read_text().split(';active=set(')[0];exec(compile(prefix+'\n','native_sources','exec'))
targets=targets[:5]
from flint import nmod_mat
from collections import Counter
prime=1000000007;ts=set(m[:12]for p in targets for m in p.monoms());columns={}
for i,p in enumerate(rows):
 for m in set(m[:12]for m in p.monoms()):columns.setdefault(m,[]).append(i)
zero_columns={m:inds for m,inds in columns.items()if m not in ts};subs=list(g);subs[-2]=ctx.constant(3);subs[-1]=ctx.constant(5);values=[]
for p in rows:
 pp=p.compose(*subs);values.append({m[:12]:int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for m,c in pp.to_dict().items()})
mons=sorted(zero_columns);A=nmod_mat(len(mons),len(rows),prime)
for i,m in enumerate(mons):
 for j in zero_columns[m]:A[i,j]=values[j].get(m,0)
R,rank=A.rref();print('ZERO_TARGET_CONSTRAINTS',len(mons),'rank',rank,'nullity',58-rank,flush=True)
active=set(range(len(rows)));killed=[];passes=[]
while True:
 supportgroups={}
 for m,inds in zero_columns.items():
  ss=tuple(sorted(set(inds)&active))
  if ss:supportgroups.setdefault(ss,[]).append(m)
 found=False
 for inds,mm in sorted(supportgroups.items(),key=lambda z:(len(z[0]),-len(z[1]))):
  if len(inds)>len(mm):continue
  mat=nmod_mat(len(mm),len(inds),prime)
  for i,m in enumerate(mm):
   for j,ii in enumerate(inds):mat[i,j]=values[ii].get(m,0)
  rr,rk=mat.rref()
  if rk==len(inds):
   active-=set(inds);killed.extend(inds);passes.append({'source_rows':list(inds),'equations':len(mm),'rank':rk});found=True;break
 if not found:break
print('ZERO_TARGET_FULLRANK_BLOCK_PEEL',passes,'remaining',len(active),sorted(active),flush=True)
print('REMAINING_SUPPORT_GROUPS',[(list(k),len(v))for k,v in sorted(supportgroups.items(),key=lambda z:(len(z[0]),-len(z[1])))][:20],flush=True)
Path('work/3183_zero_target_block_diagnostic.json').write_text(json.dumps({'status':'GF_GENERIC_DIAGNOSTIC_NOT_EXACT_RANK_PROOF','zero_target_columns':len(mons),'zero_constraint_rank':rank,'zero_constraint_nullity':58-rank,'fullrank_block_peeling':passes,'remaining_rows':sorted(active),'seconds':time.monotonic()-start},indent=2)+'\n')
