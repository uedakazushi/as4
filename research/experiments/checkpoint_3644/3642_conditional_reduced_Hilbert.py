from pathlib import Path
import json,itertools,time
from flint import nmod_mpoly_ctx,nmod_mat,ctx as fc
source=Path('work/3637_bootstrap_linear_numeric.py').read_text();exec(compile(source[:source.index('qmons=list')],'fresh_conditional_degree4_data','exec'));fc.threads=3;free=[1,3,4,5,6,7,8,9,11];rc=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in free),p,ordering='lex');rv=rc.gens();rz=rc.constant(0);sub=[rz for j in range(12)]
for j,g in zip(free,rv):sub[j]=g
for k,row in zip(par['linear_solved_coordinates'],par['linear_rows']):
 co=[int(nmod_mpoly(c,src).compose(*(zero for _ in range(12)),*(ctx.constant(a)for a in point)).to_dict().get((0,)*12,0))if c!='0'else 0 for c in row];assert co[k];sub[k]=-sum((co[j]*sub[j]for j in range(12)if j!=k),rz)*pow(co[k],-1,p)
assert all(not q.compose(*sub)for q in L);qr=[q.compose(*sub)for q in Q];pr=[q.compose(*sub)for q in Pf];out=[]
for deg in [4,5,6]:
 cols=[]
 for polys,dd in [(qr,deg-2),(pr,deg-4)]:
  for q in polys:
   if not q:continue
   for ii in itertools.combinations_with_replacement(range(9),dd):
    qq=q
    for j in ii:qq*=rv[j]
    cols.append(qq)
 mons=[]
 for ii in itertools.combinations_with_replacement(range(9),deg):
  m=[0]*9
  for j in ii:m[j]+=1
  mons.append(tuple(m))
 where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),len(cols),p)
 for j,q in enumerate(cols):
  for m,c in q.to_dict().items():A[where[m],j]=int(c)
 r=A.rank();rep={'degree':deg,'rows':len(mons),'columns':len(cols),'rank':r,'quotient_dimension':len(mons)-r,'seconds_total':time.monotonic()-st};print(rep,flush=True);out.append(rep);Path('work/3642_reduced_conditional_Hilbert_report.json').write_text(json.dumps({'status':'GF_CONDITIONAL_DISCOVERY_ONLY','prime':p,'point':point,'records':out},indent=2)+'\n')
 if deg==5 and len(mons)-r>12:break
