"""Reverse ONLY a cleared relation, then verify it independently on original rows.
Input trace is untrusted; final original-source integer identities are mandatory.
"""
from pathlib import Path
import gzip,struct,json,sys,time,hashlib
from flint import fmpq_poly,fmpq,fmpq_mpoly_ctx,fmpq_mpoly
assert len(sys.argv)==6
tracepath,framepath,literalprefix,metapath,outprefix=sys.argv[1:];start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k',));s=fmpq_poly([0,1]);units=[s,s-2,s-4,3*s-16,2*s-3,4*s+3];powers={}
def fpow(i,e):
 assert e>=0
 if(i,e)not in powers:powers[i,e]=units[i]**e
 return powers[i,e]
class R:
 def __init__(self,p=None,e=None,norm=True):
  self.p=p if p is not None else fmpq_poly();self.e=list(e)if e is not None else[0]*6
  if not self.p:self.e=[0]*6;return
  if norm:
   for i,f in enumerate(units):
    while self.p.degree()>0:
     q,r=divmod(self.p,f)
     if r:break
     self.p=q;self.e[i]+=1
 def __bool__(self):return bool(self.p)
 def __mul__(self,b):return R(self.p*b.p,[a+c for a,c in zip(self.e,b.e)],False)
 def __neg__(self):return R(-self.p,self.e,False)
 def __add__(self,b):
  if not self:return b
  if not b:return self
  e=[min(a,c)for a,c in zip(self.e,b.e)];p=self.p;q=b.p
  for i in range(6):
   if self.e[i]>e[i]:p=p*fpow(i,self.e[i]-e[i])
   if b.e[i]>e[i]:q=q*fpow(i,b.e[i]-e[i])
  return R(p+q,e)
 def cleared(self,minimum):
  p=self.p
  for i in range(6):
   if self.e[i]>minimum[i]:p=p*fpow(i,self.e[i]-minimum[i])
  return p
zero=R()
def fromtext(text):
 p=fmpq_mpoly(text,pc);d=p.to_dict();assert all(len(e)==1 for e in d);return R(fmpq_poly([d.get((i,),0)for i in range(p.total_degree()+1)]))
def textpoly(p):return str(pc.from_dict({(i,):p[i]for i in range(p.degree()+1)if p[i]}))
data=gzip.open(tracepath,'rb').read();at=0
def r32():
 global at
 x,=struct.unpack_from('<I',data,at);at+=4;return x
def r64():
 global at
 x,=struct.unpack_from('<Q',data,at);at+=8;return x
def string():
 global at
 n=r32();x=data[at:at+n].decode();at+=n;return x
def unit():
 global at
 q=fmpq(string());e=struct.unpack_from('<6q',data,at);at+=48;return R(fmpq_poly([q]),e,False)
def polynomial():
 n=r32();d={}
 for _ in range(n):
  e=r32();c=int(string());assert e<256 and e not in d;d[e]=c
 return R(fmpq_poly([d.get(i,0)for i in range(max(d,default=-1)+1)]))
assert r32()==0x41533441 and r32()==1;ns=r32();nt=r32();keys=[];initial={}
for _ in range(ns+nt):
 key=r32();assert key not in initial;keys.append(key);initial[key]=unit()
npv=r32();events=[]
for _ in range(npv):
 pivot=r32();row=r64();count=r32();updates=[];seen=set()
 for _ in range(count):
  key=r32();assert key in initial and key!=pivot and key not in seen;seen.add(key);beta=unit();p1=polynomial();a1=polynomial();assert p1 and p1.p.degree()==0;updates.append((key,beta*p1,beta*a1))
 events.append((pivot,row,updates))
assert at==len(data)and len({x[0]for x in events})==npv
frame=json.load(open(framepath));selected=frame['selected_actual_residual_source_keys'];targets=frame['target_keys'];assert targets==keys[ns:]and len(selected)==frame['sources'];meta=json.load(gzip.open(metapath,'rt'));columnunits={c['key']:R(fmpq_poly([fmpq(c['QQscalar'])]),c['factor_powers'],False)for c in meta['columns']};assert set(columnunits)==set(keys)
print('UNTRUSTED_ACTUAL_OPERATOR_TRACE_LOADED',npv,'seconds',time.monotonic()-start,flush=True);records=[]
with open(outprefix+'_proposal.txt','w')as out:
 for t,target in enumerate(targets):
  literalpath=Path(literalprefix+f'.target{t}.literal.json.gz');lit=json.load(gzip.open(literalpath,'rt'));assert lit['target_key']==target;N=[fromtext(x)for x in lit['cleared_residual_source_numerators']];D=fromtext(lit['common_denominator']);assert len(N)==len(selected);w={k:v for k,v in zip(selected,N)if v};w[target]=-D
  for j,(pivot,row,updates)in enumerate(reversed(events)):
   assert pivot not in w or not w[pivot];pivotweight=zero
   for key,alpha,eta in updates:
    old=w.get(key,zero)
    if not old:continue
    pivotweight=pivotweight+(-(old*eta));w[key]=old*alpha
   if pivotweight:w[pivot]=pivotweight
   if(j+1)%25==0:print('REVERSE_EXACT_WITNESS_RELATION',target,j+1,'sources',len(w),'seconds',time.monotonic()-start,flush=True)
  for key in list(w):w[key]=w[key]*initial[key]*columnunits[key]
  assert not(set(w)-set(keys));assert all(not w.get(k,zero)for k in targets if k!=target)
  minimum=[min([0]+[v.e[i]for v in w.values()if v])for i in range(6)];cleared={k:v.cleared(minimum)for k,v in w.items()if v};den=-cleared[target];assert den
  for k in keys[:ns]:out.write('('+textpoly(cleared.get(k,fmpq_poly()))+')/('+textpoly(den)+');\n')
  records.append({'target_key':target,'original_source_coefficients':ns,'nonzero_source_coefficients':sum(bool(cleared.get(k))for k in keys[:ns]),'cleared_target_multiplier_degree':den.degree(),'known_six_factor_denominator_clearing_minimum':minimum,'unknown_target_factor_inherited_from_passed_residual_identity':True,'scope':'UNVERIFIED until separate ORIGINAL root allrow integer checker passes; untrusted trace cannot establish identity.'})
  print('ORIGINAL_ROOT_WITNESS_PROPOSAL_LIFTED',target,'degree',den.degree(),'seconds',time.monotonic()-start,flush=True)
q={'status':'UNTRUSTED_REVERSE_OPERATOR_TRACE_ORIGINAL_ROOT_WITNESS_PROPOSALS_PENDING_ALL_ORIGINAL_INTEGER_ROWS','operator_trace_sha256':hashlib.sha256(Path(tracepath).read_bytes()).hexdigest(),'original_source_keys':keys[:ns],'target_keys':targets,'pivots':npv,'records':records,'proposal_sha256':hashlib.file_digest(open(outprefix+'_proposal.txt','rb'),'sha256').hexdigest(),'seconds':time.monotonic()-start};Path(outprefix+'_report.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'],flush=True)
