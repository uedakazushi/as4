from pathlib import Path
from fractions import Fraction
from math import lcm
import json,time,hashlib,resource
resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2));start=time.monotonic()
f=Path('work/8320_quadratic_finite_K_unit_candidates.json');j=json.loads(f.read_text());actual=json.load(open('work/8312_quadratic_carrier_actual_numerators.json'));assert j['input_raw_sha256']==actual['input_raw_sha256'];by={(r['source'],r['word']):r for r in actual['records']}
def check(candidate,tamper=False):
 rows=[];den=1
 for b in candidate['coefficients']:
  r=by[b['source'],candidate['word']];assert(r['q'],r['e'],r['N'])==(b['q'],b['e'],b['actual_N'])
  weights=[(int(a),int(c),Fraction(q))for a,c,q in b['polynomial_weight']]
  for a,c,q in weights:den=lcm(den,q.denominator)
  rows.append((weights,[(int(a),int(c),int(n))for a,c,n in b['actual_N']]))
 out={}
 for weights,N in rows:
  for a,b,q in weights:
   value=q.numerator*(den//q.denominator)
   for c,d,n in N:out[a+c,b+d]=out.get((a+c,b+d),0)+value*n
 if tamper:out[0,0]=out.get((0,0),0)+den
 out={key:v for key,v in out.items()if v};return out=={(0,0):den},den.bit_length()
results=[]
for candidate in j['candidates']:
 assert candidate['target_unit_N']==[[0,0,'1']]and candidate['target_known_S21_powers']==[0]*21
 passed,bits=check(candidate);assert passed;assert not check(candidate,True)[0]
 results.append(dict(word=candidate['word'],source_keys=[b['source']for b in candidate['coefficients']],independent_full_ZZ_coefficient_identity=True,common_denominator_bits=bits,tampered_constant_rejected=True))
 print('INDEPENDENT_QUADRATIC_CARRIER_UNIT_FULL_ZZ_PASS',candidate['word'],bits,flush=True)
Path('work/8324_finite_K_unit_independent_integer_certificate.json').write_text(json.dumps(dict(status='PASS_INDEPENDENT_PURE_PYTHON_FRACTION_AND_INTEGER_FULL_COEFFICIENT_QUADRATIC_CARRIER_UNITS',input_raw_sha256=j['input_raw_sha256'],unit_identity_file=str(f),unit_identity_file_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),results=results,all_actual_q_e_N_records_matched=True,unknown_parameter_inverse_used=False,matrix_operation_applied=False,seconds=time.monotonic()-start),indent=2)+'\n')
