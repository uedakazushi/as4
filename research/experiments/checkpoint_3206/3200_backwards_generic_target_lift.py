from pathlib import Path
import json,gzip,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0);po=pc.constant(1);target=int(sys.argv[1])if len(sys.argv)>1 else 0;meta=json.loads(Path('work/3194_two_parameter_coefficient_completion.json').read_text());assert 0<=target<5 and meta['target_membership']==[True]*5;nodes=meta['DAG']
def exact(a,b):q,r=divmod(a,b);assert not r;return q
class RF:
 __slots__=('n','d')
 def __init__(self,n,d=None,reduced=False):
  d=po if d is None else d;assert d
  if not n:self.n=pz;self.d=po;return
  if not reduced:
   g=n.gcd(d);n=exact(n,g);d=exact(d,g)
  lc=d.leading_coefficient();self.n=n/lc;self.d=d/lc
 def mul(self,b):
  if not self.n or not b.n:return RF(pz)
  g1=self.n.gcd(b.d);g2=b.n.gcd(self.d);return RF(exact(self.n,g1)*exact(b.n,g2),exact(self.d,g2)*exact(b.d,g1),True)
 def add(self,b,minus=False):
  if not b.n:return self
  if not self.n:return RF(-b.n if minus else b.n,b.d,True)
  if self.d==b.d:return RF(self.n-b.n if minus else self.n+b.n,self.d)
  g=self.d.gcd(b.d);a=exact(self.d,g);bb=exact(b.d,g);n=self.n*bb+(-b.n if minus else b.n)*a
  if not n:return RF(pz)
  h=n.gcd(g);return RF(exact(n,h),a*exact(b.d,h),True)
 def div(self,b):assert b.n;return self.mul(RF(b.d,b.n))
 def record(self):return {'numerator':str(self.n),'denominator':str(self.d)}
A=RF(po);B=[RF(pz)for i in range(meta['source_row_count'])];stage=time.monotonic();complete=True
for step in range(len(nodes)-1,-1,-1):
 n=nodes[step];i=n['source'];assert not B[i].n;acc=RF(pz);pivot=fmpq_mpoly(n['pivot_polynomial'],pc)
 for r in n['source_updates']:
  j=r['row'];old=B[j]
  if not old.n:continue
  c=fmpq_mpoly(r['pivot_coefficient'],pc);content=fmpq_mpoly(r['removed_content'],pc);B[j]=old.mul(RF(pivot,content));acc=acc.add(old.mul(RF(c,content)),True)
 updates=[r for r in n['target_updates']if r['target']==target];assert len(updates)<=1
 if updates:
  r=updates[0];c=fmpq_mpoly(r['pivot_coefficient'],pc);content=fmpq_mpoly(r['removed_content'],pc);old=A;A=old.mul(RF(pivot,content));acc=acc.add(old.mul(RF(c,content)),True)
 B[i]=acc
 if step%5==0:
  rec={'status':'BACKWARDS_RF_DAG_PARTIAL_NOT_FLAT_CERTIFICATE','target':target,'next_reverse_step':step-1,'A':A.record(),'B':[b.record()for b in B],'seconds':time.monotonic()-start};Path('work/3200_target_'+str(target)+'_partial.json').write_text(json.dumps(rec,indent=2)+'\n');print('BACKWARD_RF_PROGRESS',target,step,'Adegrees',A.n.total_degree(),A.d.total_degree(),'RFterms',sum(len(b.n)+len(b.d)for b in B),time.monotonic()-start,flush=True)
 if time.monotonic()-stage>150:complete=False;break
if not complete:print('BACKWARD_RF_SOFT_STOP',target,time.monotonic()-start,flush=True);sys.exit(0)
Ct=fmpq_mpoly(meta['initial_target_contents'][target],pc);weights=[]
for b,ci in zip(B,meta['initial_source_contents']):weights.append(RF(-b.n,b.d,True).mul(RF(Ct)).div(A).div(RF(fmpq_mpoly(ci,pc))))
D=po
for r in weights:D=exact(D,D.gcd(r.d))*r.d;D=D/D.leading_coefficient()
xi,eta=pc.gens();allowed=[xi,eta,xi**2-4*eta,eta-xi+1,9*eta-2*xi**2-xi+1];H=D;removed=[]
for f in allowed:
 k=0
 while H.total_degree()>0:
  q,rem=divmod(H,f)
  if rem:break
  H=q;k+=1
 removed.append(k)
H=H/H.leading_coefficient();cleared=[exact(D,r.d)*r.n for r in weights]
print('BACKWARD_RF_FLAT_WEIGHTS_PREPARED',target,'Ddegree',D.total_degree(),'nonunit_Hdegree',H.total_degree(),'nonzero_weights',sum(bool(r.n)for r in weights),time.monotonic()-start,flush=True)
# Independent full coefficient check against the original projected numerators.
ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex')
with gzip.open('work/3195_portable_generic_prefix_and_projection_witness.json.gz','rt')as st:pw=json.load(st)
def coefficients(text):
 p=fmpq_mpoly(text,ctx);dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(v)for m,v in dd.items()}
original_target=coefficients(pw['expected_projected_targets'][str(meta['target_indices'][target])]['polynomial']);answer={m:-D*c for m,c in original_target.items()}
for position,(oldindex,c)in enumerate(zip(meta['initial_selected_source_indices'],cleared)):
 if not c:continue
 source=coefficients(pw['expected_projected_sources'][str(oldindex)]['polynomial'])
 for m,p in source.items():answer[m]=answer.get(m,pz)+c*p
assert all(not p for p in answer.values())
report={'status':'FULL_NATIVE_QQ_FLAT_GENERIC_PLANE_IDENTITY_PASS_NOT_ALL_CLOSED_PROOF','target':target,'common_denominator_D':str(D),'nonunit_multiplier_H':str(H),'H_degree':int(H.total_degree()),'removed_allowed_unit_powers':removed,'rational_weights':[r.record()for r in weights],'cleared_weights':[str(p)for p in cleared],'full_original_projected_identity':'D*target=sum cleared_weights*source','source_indices':meta['initial_selected_source_indices'],'all_compact_coefficients_checked':len(answer),'seconds':time.monotonic()-start};Path('work/3200_target_'+str(target)+'_flat_identity.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],target,time.monotonic()-start,flush=True)
