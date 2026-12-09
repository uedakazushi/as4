from pathlib import Path
import time,functools,json,gzip,sys
s=Path('work/3983_fractionfree_source_check.py').read_text();s=s[:s.index('for j in indices:')];exec(compile(s,'fractionfree_reduced_input','exec'));start=time.monotonic();rr=[]
for ss in Path('work/3981_reconstructed_tangent.txt').read_text().splitlines():
 ss=ss.strip().rstrip(';')
 if ')/('in ss:
  a,b=ss.split(')/(',1);n=fmpq_mpoly(a[1:],C);d=fmpq_mpoly(b[:-1],C)
 else:n=fmpq_mpoly(ss,C);d=C.constant(1)
 rr.append((n,d))
assert len(rr)==48;assert rr[0][0]==rr[0][1]and all(not n for n,d in rr[1:6]);ee=lcd(rr);MM=[sum((lift(n*(ee//d))*h**j for j,(n,d)in enumerate(rr[6*i:6*i+6])),K.constant(0))for i in range(8)]+[K.constant(0)];print('TANGENT_FRACTIONFREE_INPUT','maxterms',max(map(len,MM)),'denlen',len(ee),'degrees',ee.degrees(),'seconds',time.monotonic()-start,flush=True);Path('work/3987_parsed_tangent_functions.json.gz').write_bytes(gzip.compress(json.dumps({'functions':[[str(n),str(d)]for n,d in rr],'common_denominator':str(ee),'status':'PROPOSAL_ONLY_NOT_ALL_SOURCE_VERIFIED'}).encode(),mtime=0))
@functools.cache
def deriv(ex):
 z=K.constant(0)
 for i in range(8):
  if ex[i]:
   e=list(ex);e[i]-=1;z+=ex[i]*mon(tuple(e))*MM[i]
 return z
for j in indices:
 q=fmpq_mpoly(raw['source'][j],src);group={}
 for ex,c in q.to_dict().items():
  e=tuple(int(ex[k])for k in free);pa=(0,)+tuple(int(n)for n in ex[12:]);group[e]=group.get(e,K.constant(0))+K.from_dict({pa:c})
 print('EXACT_TANGENT_BEGIN',j,time.monotonic()-start,flush=True);z=sum((co*deriv(ex)for ex,co in group.items()),K.constant(0));print('EXACT_TANGENT_NUMERATOR',j,len(z),time.monotonic()-start,flush=True);quot,rem=divmod(z,F);assert not rem,('nonzero exact tangent remainder',j);print('EXACT_TANGENT_IDENTITY_PASS',j,len(quot),time.monotonic()-start,flush=True)
