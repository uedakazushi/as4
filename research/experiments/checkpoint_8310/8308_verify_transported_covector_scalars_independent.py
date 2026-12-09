from pathlib import Path
import json,sys,sympy as S
k,t=S.symbols('k tau');data=json.load(open(sys.argv[1]));candidate=json.load(open(sys.argv[2]));records={x['source']:x for x in data['records']};assert candidate['input_raw_sha256']==data['output_raw_sha256']
def poly(N):return S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in N},(k,t),domain='QQ')
checks=0;protected=set(candidate['protected_sources']);dest=set()
for op in candidate['operations']:
 a=records[op['destination']];dest.add(a['source']);total=poly(op['remainder_N'])
 for donor in op['donors']:
  b=records[donor['source']];assert b['source']in protected
  Q=poly(donor['polynomial_coefficient']);total+=Q*poly(b['N']);scalar=donor['literal_scalar']
  assert poly(scalar['N'])*S.Rational(scalar['q'])==Q*S.Rational(a['q'])/S.Rational(b['q'])
  assert scalar['e']==[x-y for x,y in zip(a['e'],b['e'])];checks+=1
 assert total==poly(a['N'])
assert not dest&protected
result=dict(status='PASS_INDEPENDENT_SYMPY_TRANSPORTED_G27_FILL_COVECTOR_DIVISION_AND_ALL_LITERAL_R_SCALARS',input_raw_sha256=candidate['input_raw_sha256'],transported_E_trace_raw_sha256=data['literal_trace_raw_sha256'],source_destination_operations=len(dest),independent_polynomial_weight_checks=checks,protected_donors_disjoint=True,unknown_polynomial_inverse_used=False,actual_changed_source_NN_still_requires_full_preview=True,matrix_operation_applied=False,covector_is_actual_remaining_row=False,source_fill_covector_heuristic_only=True)
Path(sys.argv[3]).write_text(json.dumps(result,indent=2)+'\n');print('POLYNOMIAL_DIVISION_INDEPENDENT_PASS',len(dest),checks)
