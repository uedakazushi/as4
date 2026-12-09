from pathlib import Path
from fractions import Fraction
from flint import fmpz
import gzip,json,struct,hashlib,time
start=time.monotonic();d=json.load(open('work/7025_current299_second_prime_jets.json'));p=d['prime'];assert p==1000000009 and fmpz(p).is_prime();samples=d['sampled_actual_entry_jets'];assert len(samples)==4
old=json.load(open('work/7023_current299_multi_point_first_jets.json'));assert[(q['name'],q['source_rank'],q['augmented_rank'],q.get('first_order_jet_source_rank'),q.get('first_order_jet_augmented_rank'))for q in old['points']]==[(q['name'],q['source_rank'],q['augmented_rank'],q.get('first_order_jet_source_rank'),q.get('first_order_jet_augmented_rank'))for q in d['points']]
path=Path(d['input']);records={}
with gzip.open(path,'rb')as f:
 for offset in sorted({s['entry_raw_offset']for s in samples}):
  s=next(q for q in samples if q['entry_raw_offset']==offset);f.seek(s['column_raw_offset']);key,nr=struct.unpack('<II',f.read(8));assert key==s['key'];f.seek(offset);word,nq=struct.unpack('<QI',f.read(12));assert word==s['word_row'];q=Fraction(f.read(nq).decode());ep=struct.unpack('<13q',f.read(104));nn=struct.unpack('<I',f.read(4))[0];terms=[]
  for _ in range(nn):
   ex,nc=struct.unpack('<II',f.read(8));assert ex>>16==0;terms.append((ex,int(f.read(nc))))
  records[offset]=(q,ep,terms)
 while f.read(1048576):pass # Complete CRC/integrity check.
def C(c):return(c%p,0,0)
def add(a,b):return tuple((x+y)%p for x,y in zip(a,b))
def neg(a):return tuple(-x%p for x in a)
def sub(a,b):return add(a,neg(b))
def mul(a,b):return(a[0]*b[0]%p,(a[1]*b[0]+a[0]*b[1])%p,(a[2]*b[0]+a[0]*b[2])%p)
def inv(a):
 v=pow(a[0],-1,p);return(v,-a[1]*v*v%p,-a[2]*v*v%p)
def power(a,n):
 if n<0:a=inv(a);n=-n
 out=C(1)
 while n:
  if n&1:out=mul(out,a)
  a=mul(a,a);n//=2
 return out
checked=[];negative=None
for s in samples:
 k=(s['kappa_mod_p'],1,0);t=(s['tau_mod_p'],0,1);q,ep,terms=records[s['entry_raw_offset']];sf=[k,t,sub(t,C(2)),sub(t,C(4)),add(sub(mul(k,k),mul(k,t)),add(mul(C(2),k),C(1))),sub(k,C(1)),add(k,C(1)),add(sub(mul(add(k,C(5)),t),mul(C(6),k)),C(6)),sub(add(mul(add(mul(C(5),k),C(1)),t),mul(C(6),k)),C(6)),sub(k,C(2)),sub(mul(C(2),k),C(1)),sub(k,C(8)),sub(mul(C(8),k),C(1))];assert all(a[0]for a in sf)and q.denominator%p
 unit=C(q.numerator*pow(q.denominator,-1,p)%p)
 for a,e in zip(sf,ep):unit=mul(unit,power(a,e))
 N=C(0);moncache={}
 for ex,c in terms:
  if ex not in moncache:moncache[ex]=mul(power(k,ex&255),power(t,ex>>8))
  N=add(N,mul(C(c),moncache[ex]))
 v=mul(unit,N);assert v==(s['value'],s['kappa_derivative'],s['tau_derivative']),('ACTUAL_DUAL_NUMBER_SAMPLE_MISMATCH',s,v)
 if negative is None and terms:
  ex,c=terms[0];bad=add(v,mul(unit,moncache[ex]))
  if bad[0]!=v[0]:negative=dict(key=s['key'],word_row=s['word_row'],parameter_exponent_packed=ex,original_integer_coefficient=str(c),changed_integer_coefficient=str(c+1),value_delta=(bad[0]-v[0])%p)
 checked.append(dict(name=s['name'],key=s['key'],word_row=s['word_row'],value_and_both_derivatives_match=True))
assert negative
h=hashlib.file_digest(path.open('rb'),'sha256').hexdigest();assert h==json.load(open('work/6986_actual_combined_row_projection_prefix_independent.json'))['result_file_sha256']
r=dict(status='PASS_INDEPENDENT_ACTUAL_SOURCE_TARGET_FIRST_JET_SAMPLES_BY_DUAL_NUMBER_ARITHMETIC_AND_SECOND_PRIME_RANK_PATTERN_DIAGNOSTIC_ONLY',input=str(path),input_compressed_sha256=h,samples_checked=checked,all_four_actual_values_and_eight_derivatives_match=True,second_prime_point_and_jet_rank_pattern_matches_first_prime=True,gzip_integrity_to_EOF_verified=True,actual_integer_coefficient_plus_one_rejected_by_fixed_sample_certificate=negative,seconds=time.monotonic()-start,scope='Independent actual sampled jet implementation check and two-prime finite rank diagnostics only. No char0 rank upper bound, uniform membership/nonmembership, AS exclusion or classification result.')
Path('work/7026_independent_actual_jet_samples.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
