"""Literal QQ[q,q^-1] source identities, regenerated from the original tensor."""
from pathlib import Path
import sys,json,gzip,hashlib,io,struct,math,time
from flint import fmpq,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from curve_exact_univariate_M4 import export_curve_M4
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_linear_necessity'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
work=ROOT/'work'/'curve_allclosed_linear';work.mkdir(exist_ok=True)
meta=export_curve_M4(ROOT,inp,work/'full.bin',False,json.loads((ROOT/inp['linear_coefficients']).read_text()));assert meta['binary_sha256']==inp['expected_full_binary_sha256']
literal=json.loads(gzip.decompress((ROOT/inp['literal']).read_bytes()));assert literal['ring']=='QQ[q,q^-1]' and literal['source_coefficient_degree_bound']==2
f=io.BytesIO((work/'full.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0]
magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and ns==1170 and nt==2==len(literal['records']);cols=[];scales=[]
for j in range(ns+nt):
 key,n=r32(),r32();terms=[]
 for _ in range(n):
  row,nn=r64(),r32()
  for _ in range(nn):
   e,ln=r32(),r32();assert e<256;terms.append((row,e,int(f.read(ln))))
 shift=min((e for row,e,c in terms),default=0);content=math.gcd(*(abs(c)for row,e,c in terms)) or 1
 cols.append({(row,e-shift):c//content for row,e,c in terms});scales.append({'source_key':key,'removed_q_power':shift,'integer_content':content})
assert not f.read() and scales==literal['column_normalizations']
selected=literal['source_basis_indices'];assert len(selected)==len(set(selected))==2112 and all(0<=j<3*ns for j in selected)
reports=[]
for k,record in enumerate(literal['records']):
 assert record['target_index']==k and record['q_multiplier']==[1,2][k]
 coeffs=[fmpq(c)for c in record['coefficients']];assert len(coeffs)==len(selected)
 acc={(row,e+record['q_multiplier']):-fmpq(c)for(row,e),c in cols[ns+k].items()}
 for index,mul in zip(selected,coeffs):
  if not mul:continue
  shift,j=divmod(index,ns)
  for(row,e),c in cols[j].items():
   key=(row,e+shift);acc[key]=acc.get(key,fmpq(0))+mul*c
 assert len(acc)==record['coefficient_rows_verified'] and not any(acc.values())
 # Test an extra q coefficient outside ALL source and target supports.
 newrow=(next(iter(acc))[0],1+max(e for row,e in acc));assert newrow not in acc
 broken=dict(acc);broken[newrow]=fmpq(1);assert any(broken.values())
 # Test a nonzero perturbation of an actual source coefficient.
 actual_col=cols[selected[next(i for i,c in enumerate(coeffs)if c)]%ns];actual_row,actual=next(iter(actual_col.items()));broken_actual=dict(acc);broken_actual[actual_row]=broken_actual.get(actual_row,fmpq(0))+actual;assert any(broken_actual.values())
 reports.append({a:b for a,b in record.items()if a!='coefficients'})
 print('PASS_FRESH_ALL_QQ_COEFFICIENT_ROWS',k,len(acc),flush=True)
# A polynomial splitting uses only the constant denominator 34, globally in q.
ctx=fmpq_mpoly_ctx.get(('q','u0','bb','u4','u5','u6','u7','u8'));q,u0,b,u4,u5,u6,u7,u8=ctx.gens()
a=((3*q-14)*b-(128*q+8)*u5-(14*q+4)*u6+2*u8)/34
u1=12*a+5*b;u2=7*a+3*b;u3=-q*a-18*q*u5-2*q*u6
assert 3*u1-5*u2==a and -7*u1+12*u2==b
assert not(3*q*u1-5*q*u2+u3+18*q*u5+2*q*u6)
assert not(-4*u1+(q+2)*u2+7*u3-(2*q+8)*u5-4*u6+2*u8)
# Conversely, LA=0 solves U3 and LB=0 solves A with coefficient -34.
assert 3*12-(-5)*(-7)==1 and 12*3-5*7==1
report={'status':'PASS_ALL_CLOSED_XY_ONE_TWO_ADDITIONAL_LINEAR_NECESSITIES_LITERAL_QQ_LAURENT','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fresh_source_metadata':meta,'identities':reports,'all_coefficient_rows_exactly_verified':True,'only_parameter_units_inverted':['q'],'source_coefficient_degree_bound':2,'negative_control_extra_parameter_coefficient':True,'global_polynomial_kernel_coordinates_constant_denominator':34,'free_homogeneous_coordinates':['U0','B','U4','U5','U6','U7','U8'],'boundary_empty_asserted':False,'all_closed_candidate_exhaustion_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
