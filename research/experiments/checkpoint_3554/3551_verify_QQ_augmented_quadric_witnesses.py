from pathlib import Path
import json,gzip,math,itertools,functools,sys,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();weight=int(sys.argv[1])if len(sys.argv)>1 else 0;prefix='work/3550_augmented_source1_weight'+str(weight);lines=Path(prefix+'_candidate_weights.txt').read_text().splitlines();p,w,_,ss,ts=map(int,lines[0].split());assert w==weight and ss==4 and ts==1;bound=math.isqrt(p//2)
def rr(c):
 if not c:return fmpq(0)
 r0,r1=p,c;t0,t1=0,1
 while r1>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if t1<0:r1,t1=-r1,-t1
 assert t1 and abs(t1)<=bound and math.gcd(r1,t1)==1
 return fmpq(r1,t1)
candidates=[];at=2
while at<len(lines):
 head=lines[at].split();assert head[0]=='CANDIDATE';residual=int(head[3]);H=list(map(int,lines[at+1].split()));n=int(lines[at+2]);W=[tuple(map(int,z.split()))for z in lines[at+3:at+3+n]];at+=3+n
 if residual==0:candidates.append((list(map(rr,H)),[(j,rr(c))for j,c in W]))
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));Q=json.loads(gzip.decompress(Path('work/3491_global_QQ_low_quadrics_d2.json.gz').read_bytes()));ids=list(map(int,Path(prefix+'_target_groups.txt').read_text().split()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();v=g[:12];pars=g[12:];zero=ctx.constant(0);pm=[pars[0]**a*pars[1]**b*pars[2]**c for a,b,c in Q['parameter_monomials']];C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((fmpq_mpoly(c,ctx)*v[k]for k,c in enumerate(D['global_kernel_numerator'][row])if c!='0'),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Kdata=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.json'));known=[fmpq_mpoly(Kdata['records'][j]['quadric'],ctx)for j in Kdata['independent_record_indices']];cubics=list(itertools.combinations_with_replacement(range(12),3));
P=pf(tuple(range(6)));pfsets=list(itertools.combinations(range(12),8));paramshift=[ctx.constant(1),*pars];out=[]
for i,(H,W)in enumerate(candidates):
 assert len(H)==len(ids);quad=zero
 for c,j in zip(H,ids):
  if not c:continue
  row=Q['rows'][j]
  for k,(a,b)in enumerate(Q['coordinate_monomials']):quad+=c*sum((fmpq(row[k*len(pm)+l])*pm[l]for l in range(len(pm))),zero)*v[a]*v[b]
 co=quad.leading_coefficient();quad/=co;W=[(j,c/co)for j,c in W];total=P*quad
 for j,c in W:
  raw,shift=divmod(j,4)
  if raw<5940:
   pfid,vj=divmod(raw,12);term=v[vj]*pf(pfsets[pfid])
  else:
   qi,mi=divmod(raw-200000,364);term=known[qi]
   for vi in cubics[mi]:term*=v[vi]
  total+=c*paramshift[shift]*term
 assert not total,('QQ_IDENTITY_FAILURE',weight,i,len(total));out.append({'quadric':str(quad),'source_weights':[{'raw_source_key':j//4,'parameter_shift':j%4,'coefficient':str(c)}for j,c in W]});print('PASS_ORIGINAL_QQ_NECESSARY_QUADRIC_IDENTITY','weight',weight,'number',i,'source_terms',len(W),'quadric',quad,'seconds',time.monotonic()-st,flush=True)
report={'status':'PASS_ORIGINAL_QQ_DAG_NECESSARY_QUADRIC_IDENTITIES','weight':weight,'identity_count':len(out),'records':out,'source_definition':'Rawkey<5940=12*lex8Pf_index+variable_index; rawkey>=200000=200000+364*known_quadric_index+lexcubic_index. Shift0,1,2,3 means1,x,y,t. Identity P*quadric+sum(coeff*shift*source)=0.','scope':'Necessary for every rawrank6candidate with P nonzero. Noambientexhaustion yet.','seconds':time.monotonic()-st};Path('work/3551_exact_QQ_augmented_quadric_weight'+str(weight)+'.json').write_text(json.dumps(report,indent=2)+'\n');print('QQ_QUADRIC_IDENTITIES_DONE',weight,len(out),time.monotonic()-st,flush=True)
