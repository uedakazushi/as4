from pathlib import Path
import json,gzip,itertools,math,time,functools
from flint import fmpq,nmod_mpoly,nmod_mpoly_ctx,nmod_mat
st=time.monotonic();prefix='work/3568_raw_D1_cross_T2_weight2';p=1000000007;Q=json.loads(gzip.decompress(Path('work/3491_global_QQ_low_quadrics_d2.json.gz').read_bytes()));ctx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),p,ordering='lex');g=ctx.gens();z=ctx.constant(0);target=[]
def co(s):
 q=fmpq(s);return int(q.numerator)*pow(int(q.denominator),-1,p)%p
for row in Q['rows']:
 d={}
 for j,(a,b)in enumerate(Q['coordinate_monomials']):
  for k,mm in enumerate(Q['parameter_monomials']):
   c=co(row[j*len(Q['parameter_monomials'])+k])
   if c:
    v=[0]*12;v[a]+=1;v[b]+=1;d[tuple(v)+tuple(mm)]=c
 target.append(ctx.from_dict(d))
meta=[tuple(map(int,s.split()))for s in Path(prefix+'_target_groups.txt').read_text().splitlines()]
def shift(m):return g[12]**(m&255)*g[13]**((m>>8)&255)*g[14]**((m>>16)&255)
target=[target[j]*shift(m)for j,m in meta];lines=Path(prefix+'_candidate_weights.txt').read_text().splitlines();at=2;out=[];zero=0
while at<len(lines):
 head=lines[at].split();number=int(head[1]);residual=int(head[3]);H=list(map(int,lines[at+1].split()));n=int(lines[at+2]);W=[tuple(map(int,l.split()))for l in lines[at+3:at+3+n]];at+=3+n
 assert residual==0 and len(H)==len(target)
 q=sum((c*t for c,t in zip(H,target)if c),z)
 if not q:zero+=1;continue
 norm=pow(int(q.leading_coefficient()),-1,p);q*=norm;W=[(j,c*norm%p)for j,c in W];out.append({'number':number,'quadric_GF':str(q),'weights':W,'quadric_terms':len(q)})
R=json.load(open('work/3555_reflected_quadric_report.json'));known=[nmod_mpoly(s,ctx)for s in R['original']+[R['reflected'][j]for j in [0,2]]];qmons=list(itertools.combinations_with_replacement(range(12),2));ranks=[]
for point in [[2,3,7],[3,5,11]]:
 rows=[]
 for q in known+[nmod_mpoly(d['quadric_GF'],ctx)for d in out]:
  dic=q.compose(*g[:12],*(ctx.constant(c)for c in point)).to_dict();rows.append([int(dic.get(tuple(int(i==a)+int(i==b)for i in range(12))+(0,0,0),0))for a,b in qmons])
 ranks.append({'point':point,'combined_rank':nmod_mat(rows,p).rank()})
report={'status':'GF_CROSSWEIGHT_TARGET_SCREEN_NOT_QQ_PROOF','prefix':prefix,'zero_quadric_relations':zero,'nonzero_quadric_relations':len(out),'ranks':ranks,'records':out,'seconds':time.monotonic()-st};Path('work/3571_crossweight_GF_screen.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k!='records'},flush=True)
