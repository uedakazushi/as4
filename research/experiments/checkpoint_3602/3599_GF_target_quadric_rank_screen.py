from pathlib import Path
import json,sys,itertools,time
from flint import nmod_mpoly_ctx,nmod_mpoly,nmod_mat
st=time.monotonic();prefix=sys.argv[1];ls=Path(prefix+'_candidate_weights.txt').read_text().splitlines();p,*_=map(int,ls[0].split());meta=[tuple(map(int,s.split()))for s in Path(prefix+'_target_groups.txt').read_text().splitlines()];rec=[];at=2
while at<len(ls):
 head=ls[at].split();number=int(head[1]);res=int(head[3]);H=list(map(int,ls[at+1].split()));n=int(ls[at+2]);at+=3+n
 if not res:rec.append((number,H))
I=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));known=I['known_six_quadrics']+[r['quadric']for r in I['records']]+[I['reflected_quadric']];ctx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),p,ordering='lex');g=ctx.gens();qmons=list(itertools.combinations_with_replacement(range(12),2));out=[]
for point in [[2,3,7],[3,5,11]]:
 rows=[]
 for s in known:
  d=nmod_mpoly(s,ctx).compose(*g[:12],*(ctx.constant(c)for c in point)).to_dict();rows.append([int(d.get(tuple(int(k==a)+int(k==b)for k in range(12))+(0,0,0),0))for a,b in qmons])
 shifts=[pow(point[0],m&255,p)*pow(point[1],(m>>8)&255,p)*pow(point[2],(m>>16)&255,p)%p for _,m in meta]
 for num,H in rec:
  row=[0]*78
  for co,(j,m),shift in zip(H,meta,shifts):row[j]=(row[j]+co*shift)%p
  rows.append(row)
 out.append({'point':point,'known_rank':nmod_mat(rows[:15],p).rank(),'combined_rank':nmod_mat(rows,p).rank()})
R={'status':'GF_TARGET_QUADRIC_RANK_DIAGNOSTIC_NOT_QQ_PROOF','prefix':prefix,'prime':p,'candidate_count':len(rec),'ranks':out,'seconds':time.monotonic()-st};Path(prefix+'_GF_rank_screen.json').write_text(json.dumps(R,indent=2)+'\n');print(R,flush=True)
