"""Independent QQ[s] replay using deliberately different fraction-free updates.
Native updates use p/gcd(p,a); this replay uses p then normalizes columns
with only declared factors and QQ constants. Compare ALL actual output entries.
"""
from pathlib import Path
import gzip,struct,json,time,hashlib,sys
from flint import fmpq_poly,fmpq
start=time.monotonic();s=fmpq_poly([0,1]);one=fmpq_poly([1]);units=[s,s-2,s-4,3*s-16,2*s-3,4*s+3]
def readraw(path):
 data=gzip.open(path,'rb').read()if str(path).endswith('.gz')else Path(path).read_bytes();magic,zero,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and zero==0;at=16;cols={};keys=[]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',data,at);at+=8;keys.append(key);c={}
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',data,at);at+=12;coeff=[0]*256
   for _ in range(nn):
    e,n=struct.unpack_from('<II',data,at);at+=8;assert e<256 and coeff[e]==0;coeff[e]=int(data[at:at+n]);at+=n
   p=fmpq_poly(coeff);assert p and row not in c;c[row]=p
  assert key not in cols;cols[key]=c
 assert at==len(data);return cols,keys[:ns],keys[ns:],hashlib.sha256(data).hexdigest()
def split(p):
 assert p;q=p;ex=[]
 for f in units:
  e=0
  while q.degree()>0:
   div,rem=divmod(q,f)
   if rem:break
   q=div;e+=1
  ex.append(e)
 assert q.degree()==0,('not a declared unit',str(p));return q[0],ex
class Unit:
 def __init__(self):self.q=fmpq(1);self.e=[0]*6
 def apply(self,p,inverse=False):
  q,e=split(p);self.q=self.q/q if inverse else self.q*q
  self.e=[a+(-b if inverse else b)for a,b in zip(self.e,e)]
 def rational(self):
  a=fmpq_poly([self.q]);b=one
  for f,e in zip(units,self.e):
   if e>=0:a*=f**e
   else:b*=f**(-e)
  return a,b
 def dictionary(self):return {'QQscalar':str(self.q),'factor_powers':self.e}
def normalize(c,u):
 if not c:return
 # All-polynomial gcd identifies common divisibility, but only known factors removed.
 h=next(iter(c.values()));h=h/h[h.degree()]
 for p in c.values():
  if h.degree()==0:break
  h=h.gcd(p)
 allowed=one
 for f in units:
  while h.degree()>0:
   q,r=divmod(h,f)
   if r:break
   h=q;allowed*=f
 if allowed.degree():
  for row in c:
   q,r=divmod(c[row],allowed);assert not r;c[row]=q
  if u:u.apply(allowed,True)
 first=c[min(c)];q=first[first.degree()]
 if q!=1:
  for row in c:c[row]/=q
  if u:u.apply(fmpq_poly([q]),True)
inputpath=sys.argv[1]if len(sys.argv)>1 else'work/7044_actual_fixed_kappa3_source_raw_univariate.bin.gz';outputpath=sys.argv[2]if len(sys.argv)>2 else'work/7048_actual_fixed_kappa3_unit_prefix_residual.bin.gz';pvpath=sys.argv[3]if len(sys.argv)>3 else'work/7048_actual_fixed_kappa3_unit_prefix_pivots.txt';reportpath=sys.argv[4]if len(sys.argv)>4 else'work/7048_actual_fixed_kappa3_unit_prefix_report.json';outprefix=sys.argv[5]if len(sys.argv)>5 else'work/7063_actual_fixed_kappa3_independent_prefix'
cols,sourcekeys,targetkeys,ih=readraw(inputpath);scales={key:Unit()for key in targetkeys};pvs=Path(pvpath).read_text().split();assert int(pvs[0])==0 and len(pvs)==2+2*int(pvs[1]);events=list(zip(map(int,pvs[2::2]),map(int,pvs[3::2])))
for key,c in cols.items():normalize(c,scales.get(key))
print('INDEPENDENT_QQ_UNIVARIATE_INPUT_LOADED',len(sourcekeys),len(targetkeys),'seconds',time.monotonic()-start,flush=True)
coordinates=0
for step,(key,row)in enumerate(events):
 assert key in sourcekeys and key in cols and row in cols[key];pivot=cols[key];p=pivot[row];split(p)
 for j,c in list(cols.items()):
  if j==key or row not in c:continue
  a=c[row];allrows=set(c)|set(pivot);new={}
  for r in allrows:
   x=p*c.get(r,fmpq_poly())-a*pivot.get(r,fmpq_poly());coordinates+=1
   if x:new[r]=x
  assert row not in new
  if j in scales:scales[j].apply(p)
  normalize(new,scales.get(j));cols[j]=new
 del cols[key]
 print('INDEPENDENT_QQ_EXACT_DIFFERENT_GAUSSIAN_UPDATE',step+1,'coordinates',coordinates,'seconds',time.monotonic()-start,flush=True)
expected,esk,etk,oh=readraw(outputpath);report=json.load(open(reportpath));native={r['key']:r for r in report['target_unit_scales']};assert targetkeys==etk and set(expected)=={k for k,c in cols.items()if c or k in targetkeys};checked=0;negative=False;ratios=[]
for key,c in expected.items():
 got=cols[key];assert set(c)==set(got)
 if not c:continue
 row=min(c)
 if key in scales:
  u=Unit();u.q=fmpq(native[key]['QQscalar']);u.e=native[key]['factor_powers'];a,b=scales[key].rational();na,nb=u.rational();num=a*nb;den=b*na
 else:
  num=got[row];den=c[row];g=num.gcd(den);num//=g;den//=g;split(num);split(den)
 for r,v in c.items():
  assert got[r]*den==v*num,(key,r);checked+=1
  if key in scales and not negative:
   assert got[r]*den!=(v+1)*num;negative=True
 if key in scales:ratios.append({'key':key,'independent_target_scale':scales[key].dictionary(),'native_target_scale':native[key]})
assert negative
q={'status':'PASS_INDEPENDENT_EXACT_QQ_UNIVARIATE_ALL_SOURCE_AND_TARGET_FIVE_PIVOT_REPLAY_USING_DIFFERENT_UPDATES_AND_NORMALIZATION','input_raw_sha256':ih,'output_raw_sha256':oh,'pivots':len(events),'all_source_keys':len(esk),'targets':len(etk),'all_nonzero_output_coordinates_checked':checked,'fraction_free_update_coordinates':coordinates,'only_six_declared_factors_and_QQ_constants_removed':True,'every_source_comparison_ratio_is_a_declared_unit':True,'targets_compared_with_exact_accumulated_unit_scales':True,'actual_output_target_plus_one_rejected':negative,'target_scale_comparison':ratios,'uses_native_p_over_gcd_update_or_primitive_algorithm':False,'seconds':time.monotonic()-start};Path(outprefix+'.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'],flush=True)
