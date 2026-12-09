"""Independent scalar replay of exact compact Gaussian values; diagnostics only."""
from pathlib import Path
from fractions import Fraction
import json,struct,sys,time,hashlib
started=time.monotonic();source,result,pivotfile,outprefix=sys.argv[1:5]
p=1000000007;k=int(sys.argv[5])if len(sys.argv)>5 else 3;t=int(sys.argv[6])if len(sys.argv)>6 else 3
sf=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6]
assert all(v%p for v in sf)
monomial={};unitvalues={}
def read(path):
 data=Path(path).read_bytes();magic,zero,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x41533455 and zero==0
 at=16;cols={};keys=[];actual_term=None
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',data,at);at+=8;keys.append(key);col={}
  for _ in range(nr):
   row,nq=struct.unpack_from('<QI',data,at);at+=12;q=Fraction(data[at:at+nq].decode());at+=nq
   powers=struct.unpack_from('<9q',data,at);at+=72
   if powers not in unitvalues:
    scale=1
    for u,e in zip(sf,powers):scale=scale*pow(u,e,p)%p
    unitvalues[powers]=scale
   scale=q.numerator*pow(q.denominator,-1,p)%p*unitvalues[powers]%p
   nn=struct.unpack_from('<I',data,at)[0];at+=4;v=0
   for _ in range(nn):
    e,nc=struct.unpack_from('<II',data,at);at+=8;co=int(data[at:at+nc]);at+=nc;assert e>>16==0
    if e not in monomial:monomial[e]=pow(k,e&255,p)*pow(t,e>>8,p)%p
    v=(v+co*monomial[e])%p
    if j==ns and actual_term is None:actual_term=dict(key=key,word_row=row,packed_parameter_exponent=e,original_integer_coefficient=str(co),changed_integer_coefficient=str(co+1),change_in_evaluated_value=scale*monomial[e]%p)
   v=v*scale%p
   if v:col[row]=v
  cols[key]=col
 assert at==len(data)
 return ns,nt,keys,cols,actual_term,hashlib.sha256(data).hexdigest()
ns,nt,keys,cols,_,source_sha=read(source);_,nt2,rkeys,expected,negative,result_sha=read(result);assert nt==nt2
values=list(map(int,Path(pivotfile).read_text().split()));_,count=values[:2];assert len(values)==2+count*2
for step in range(count):
 key,row=values[2+2*step:4+2*step];assert key in cols and cols[key].get(row,0)
 pivot=cols.pop(key);iv=pow(pivot[row],-1,p);pivot={r:v*iv%p for r,v in pivot.items()}
 for col in cols.values():
  c=col.get(row,0)
  if not c:continue
  for r,v in pivot.items():
   value=(col.get(r,0)-c*v)%p
   if value:col[r]=value
   else:col.pop(r,None)
 assert all(row not in c for c in cols.values())
 for r in rkeys:
  if r not in cols:raise AssertionError(('missing output key',r))
 if (step+1)%25==0:print('FINITE_COMPACT_REPLAY',step+1,'seconds',time.monotonic()-started,flush=True)
assert all(cols[key]==expected[key]for key in rkeys),'ACTUAL_ALL_COLUMN_VALUES_DIFFER'
assert all(key in rkeys or not col for key,col in cols.items()),'NONZERO_SOURCE_DROPPED'
assert negative and negative['change_in_evaluated_value']
key=negative['key'];row=negative['word_row'];old=expected[key].get(row,0);changed=(old+negative['change_in_evaluated_value'])%p
assert changed!=cols[key].get(row,0)
report=dict(status='PASS_INDEPENDENT_FINITE_ALL_COMPACT_VALUES_AND_ACTUAL_COEFFICIENT_NEGATIVE_DIAGNOSTIC_ONLY',prime=p,kappa=k,tau=t,source=source,source_sha256=source_sha,result=result,result_sha256=result_sha,pivots=count,all_residual_columns_checked=len(rkeys),all_source_and_target_values_match_without_projective_rescaling=True,actual_target_coefficient_negative=negative,scope='Finite diagnostic only. Does not prove characteristic-zero membership, necessity, rank bound, or full classification.',seconds=time.monotonic()-started)
Path(outprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],len(rkeys),report['seconds'],flush=True)
