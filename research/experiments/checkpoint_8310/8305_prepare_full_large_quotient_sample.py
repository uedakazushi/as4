"""Protected source elementary operations from bounded QQ polynomial division."""
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq
from fractions import Fraction
import json,time,struct,gzip,hashlib,math,collections,sys
start=time.monotonic();r=json.load(open(sys.argv[1]));ctx=fmpq_mpoly_ctx.get(('k','tau'));records=r['records'];bykey={x['source']:x for x in records}
def poly(terms):return ctx.from_dict({(a,b):fmpq(str(q))for a,b,q in terms})
P={x['source']:poly(x['N'])for x in records}
def degree(p):return max((sum(m)for m in p.to_dict()),default=-1)
def score(p):return(len(p),degree(p))
ordered=sorted(P,key=lambda j:(degree(P[j]),len(P[j]),j));protected=[1464]
assert 1464 in P
ops=[]
for key in ordered:
 if time.monotonic()-start>60:break
 if key in protected or len(P[key])>1024 or degree(P[key])>64:continue
 rem=P[key];weights={}
 for _ in range(3):
  choices=[]
  for b in protected:
   q,v=divmod(rem,P[b])
   if not q or len(q)>1024 or degree(q)>64 or degree(v)>degree(P[key])+2 or score(v)>=score(rem):continue
   choices.append((score(v),len(q),b,q,v))
  if not choices:break
  _,_,b,q,rem=min(choices,key=lambda x:x[:3]);weights[b]=weights.get(b,ctx.constant(0))+q
 weights={b:q for b,q in weights.items()if q}
 if not weights:continue
 assert rem+sum((q*P[b]for b,q in weights.items()),ctx.constant(0))==P[key]
 ops.append(dict(destination=key,donors=[dict(source=b,polynomial_coefficient=[[int(a),int(b),str(c)]for(a,b),c in q.to_dict().items()])for b,q in weights.items()],original_N=bykey[key]['N'],remainder_N=[[int(a),int(b),str(c)]for(a,b),c in rem.to_dict().items()],original_N_terms=len(P[key]),remainder_N_terms=len(rem)))
ops.sort(key=lambda x:(x['remainder_N_terms']/(x['original_N_terms']or 1),sum(len(d['polynomial_coefficient'])for d in x['donors']),x['destination']));massdata=json.load(open('work/8303_fresh_unit_donor_numerators.json'));mass={r['source']:r['NN']for r in massdata['source_mass']}
previous=json.load(open('work/8302_after_E_full_linear_division_candidates.json'));keep={op['destination']for op in previous['operations']}
large=sorted((op['destination']for op in ops if op['destination']not in keep),key=lambda key:mass[key],reverse=True)[:12]
keep.update(large);ops=[op for op in ops if op['destination']in keep]

def txt(s):
 b=str(s).encode();return struct.pack('<I',len(b))+b
def item(q,e,N):
 raw=struct.pack('<Q',0)+txt(q)+struct.pack('<21q',*e)+struct.pack('<I',len(N))
 for a,b,n in N:raw+=struct.pack('<I',a|(b<<8))+txt(n)
 return raw
raw=struct.pack('<III',0x41533445,28,21)+txt(r['output_raw_sha256'])+struct.pack('<I',len(ops))
for op in ops:
 A=bykey[op['destination']];raw+=struct.pack('<II',op['destination'],len(op['donors']))
 for donor in op['donors']:
  B=bykey[donor['source']];coeff=[(a,b,Fraction(q))for a,b,q in donor['polynomial_coefficient']];den=math.lcm(*(q.denominator for a,b,q in coeff));ints=[(a,b,q.numerator*(den//q.denominator))for a,b,q in coeff];g=math.gcd(*(n for a,b,n in ints));N=[(a,b,n//g)for a,b,n in ints];q=Fraction(A['q'])/Fraction(B['q'])*Fraction(g,den);e=[a-b for a,b in zip(A['e'],B['e'])]
  raw+=struct.pack('<I',donor['source'])+item(q,e,N);donor['literal_scalar']=dict(q=str(q),e=e,N=N)
raw+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only')
path=sys.argv[2]+'_source_ops.bin.gz';Path(path).write_bytes(gzip.compress(raw,mtime=0))
result=dict(status='CANDIDATE_PROTECTED_SOURCE_POLYNOMIAL_DIVISION_PRECONDITIONER_ONLY_NO_MATRIX_OPERATION',input_raw_sha256=r['output_raw_sha256'],literal_last_Gauss_trace_raw_sha256=r['literal_trace_raw_sha256'],protected_sources=protected,operations=ops,source_destination_operations=len(ops),source_AXPY_summands=sum(len(x['donors'])for x in ops),file=path,ops_raw_sha256=hashlib.sha256(raw).hexdigest(),seconds=time.monotonic()-start,target_unchanged_if_applied=True,strict_actual_source_NN_decrease_must_still_be_checked=True,unknown_polynomial_inverse_used=False)
Path(sys.argv[2]+'_candidates.json').write_text(json.dumps(result,indent=2)+'\n')
print('POLYNOMIAL_DIVISION_SOURCE_CANDIDATES',len(ops),result['source_AXPY_summands'],result['seconds'],flush=True)
