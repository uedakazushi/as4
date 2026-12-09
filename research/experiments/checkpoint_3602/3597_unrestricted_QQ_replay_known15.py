from pathlib import Path
import json,gzip,math,itertools,functools,sys,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_mat
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();prefix=sys.argv[1];lines=Path(prefix+'_candidate_weights.txt').read_text().splitlines();p,w,_,ss,ts=map(int,lines[0].split());bound=math.isqrt(p//2)
@functools.cache
def rr(c):
 if not c:return fmpq(0)
 r0,r1=p,c;t0,t1=0,1
 while r1>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if t1<0:r1,t1=-r1,-t1
 assert t1 and abs(t1)<=bound and math.gcd(r1,t1)==1,('RR_BOUND',c)
 return fmpq(r1,t1)
candidates=[];at=2;failed=[]
while at<len(lines):
 head=lines[at].split();assert head[0]=='CANDIDATE';number=int(head[1]);residual=int(head[3]);H=list(map(int,lines[at+1].split()));n=int(lines[at+2]);W=[tuple(map(int,z.split()))for z in lines[at+3:at+3+n]];at+=3+n
 if residual:failed.append({'number':number,'stage':'GF_RESIDUAL','rows':residual});continue
 try:candidates.append((number,list(map(rr,H)),[(j,rr(c))for j,c in W]))
 except AssertionError as e:failed.append({'number':number,'stage':'SMALL_RR_BOUND','detail':str(e)});print('RR_FAILED',number,str(e),flush=True)
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));meta=[tuple(map(int,line.split()))for line in Path(prefix+'_target_groups.txt').read_text().splitlines()];ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();v=g[:12];pars=g[12:];zero=ctx.constant(0);qmons=list(itertools.combinations_with_replacement(range(12),2));C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((fmpq_mpoly(c,ctx)*v[k]for k,c in enumerate(D['global_kernel_numerator'][row])if c!='0'),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
def mon(m):return pars[0]**(m&255)*pars[1]**((m>>8)&255)*pars[2]**((m>>16)&255)
P=pf(tuple(range(6)));pfsets=list(itertools.combinations(range(12),8));ps=list(map(int,Path(prefix+'_source_shifts.txt').read_text().split()));assert len(ps)==ss;paramshift=list(map(mon,ps));tsmon=list(map(int,lines[1].split()));assert len(tsmon)==ts;tshift=list(map(mon,tsmon));out=[]
for number,H,W in candidates:
 assert len(H)==len(meta);q=sum((c*mon(m)*v[qmons[ix][0]]*v[qmons[ix][1]]for c,(ix,m)in zip(H,meta)if c),zero)
 if not q:failed.append({'number':number,'stage':'QQ_TARGET_ZERO'});continue
 co=q.leading_coefficient();q/=co;W=[(j,c/co)for j,c in W];total=P*q
 for j,c in W:
  raw,shift=divmod(j,ss);assert raw<5940;pfid,vj=divmod(raw,12);total+=c*paramshift[shift]*v[vj]*pf(pfsets[pfid])
 if total:failed.append({'number':number,'stage':'QQ_IDENTITY_FAILURE','residual_terms':len(total)});print('QQ_REJECT',number,len(total),flush=True);continue
 out.append({'number':number,'quadric':str(q),'source_weights':[{'raw_source_key':j//ss,'parameter_shift':j%ss,'coefficient':str(c)}for j,c in W]});print('PASS_ORIGINAL_QQ_QUADRIC_IDENTITY','number',number,'source_terms',len(W),'quadric_terms',len(q),'seconds',time.monotonic()-st,flush=True)
K=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.json'));J=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));known=[fmpq_mpoly(K['records'][i]['quadric'],ctx)for i in K['independent_record_indices']]+[fmpq_mpoly(q,ctx)for q in J['new_quadrics']];Fifteen=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));known+=[fmpq_mpoly(r['quadric'],ctx)for r in Fifteen['records']]+[fmpq_mpoly(Fifteen['reflected_quadric'],ctx)];allq=known+[fmpq_mpoly(d['quadric'],ctx)for d in out];qmons=list(itertools.combinations_with_replacement(range(12),2));rows=[];indep=[]
for k,q in enumerate(allq):
 dic=q.compose(*v,ctx.constant(2),ctx.constant(3),ctx.constant(7)).to_dict();row=[dic.get(tuple(int(i==a)+int(i==b)for i in range(12))+(0,0,0),fmpq(0))for a,b in qmons]
 if fmpq_mat(rows+[row]).rank()>len(rows):rows.append(row);indep.append(k)
report={'status':'EXACT_QQ_WITNESS_REPLAY_RESULT','prefix':prefix,'weight':w,'identity_count':len(out),'failed':failed,'records':out,'source_parameter_shifts':ps,'combined_with_known_fifteen_point_rank':len(rows),'independent_indices':indep,'scope':'Only records with actual QQ identity PASS prove necessity. Finite-field/failed reconstruction records not adopted. No ambient exhaustion yet.','seconds':time.monotonic()-st};Path(prefix+'_QQ_replay.json').write_text(json.dumps(report,indent=2)+'\n');print('QQ_QUADRIC_REPLAY_DONE','identities',len(out),'failures',len(failed),'combinedQQpointRank',len(rows),'seconds',time.monotonic()-st,flush=True)
