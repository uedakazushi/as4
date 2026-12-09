from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_mixed_correction_pm_one_empty';direct=json.loads(gzip.decompress(Path('work/2541_pm_one_direct_P_squared_certificate.json.gz').read_bytes()));assert direct['status']=='PASS_BOTH_ORIGINAL_P_SQUARED_IDENTITIES';dep='certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json';literal={'direct_P_squared_identities':direct['cases'],'uniform_kernel_dependency':dep,'uniform_kernel_dependency_sha256':hashlib.sha256(Path(dep).read_bytes()).hexdigest()}
for src,dest in [('code/verify_'+slug+'.py','work/2540_two_step_verified_permanent.py'),('certificates/'+slug+'_certificate.json','work/2540_two_step_verified_certificate.json')]:
 if not Path(dest).exists():Path(dest).write_bytes(Path(src).read_bytes())
ip=Path('research_inputs')/(slug+'.json.gz');ip.write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),9,mtime=0))
source=r'''"""Entire lambda=+/-1 AS-empty proof: direct QQ P² identities in original Pf8 ideals."""
import sys,json,gzip,hashlib,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from flint import fmpq
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_mixed_correction_pm_one_empty';ip=ROOT/'research_inputs'/(SLUG+'.json.gz');literal=json.loads(gzip.decompress(ip.read_bytes()));assert hashlib.sha256((ROOT/literal['uniform_kernel_dependency']).read_bytes()).hexdigest()==literal['uniform_kernel_dependency_sha256'];data=json.loads((ROOT/literal['uniform_kernel_dependency']).read_text());rec=next(c for c in data['charts']if c['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];start=time.monotonic();results=[]
assert [case['lambda']for case in literal['direct_P_squared_identities']]==[1,-1]
for case in literal['direct_P_squared_identities']:
 lam=case['lambda'];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:lam,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);assert N[rec['compact_free_rows'],:]==s.eye(12);native=native_pfaffians(N,(x,),());ctx=native['context'];answer=ctx.constant(0);seen=set()
 for entry in case['coefficients']:
  ix=tuple(entry['pfaffian_indices']);assert len(ix)==len(set(ix))==8 and list(ix)==sorted(ix)and all(0<=j<12 for j in ix)and ix not in seen;seen.add(ix)
  quad={}
  for mon,co in entry['coefficient_quadratic']:
   assert len(mon)==12 and sum(mon)==2 and all(e>=0 for e in mon);mm=tuple(mon)+(0,);assert mm not in quad;quad[mm]=fmpq(co)
  answer+=native['pfaffian'](ix)*ctx.from_dict(quad)
 assert native['SS'] and answer==native['SS']**2
 a,b,c,dd=Y;check=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+lam*a*c],(x,),());assert check['uniform_constraint_rank']==54 and check['kernel'].cols==12;assert(check['kernel']*N[check['free_rows'],:]-N).applyfunc(s.expand)==s.zeros(66,12)
 results.append({'lambda':lam,'status':'NO_P_UNIT_RANK6_SCALAR_CYCLIC_CANDIDATES','original_full_cyclic_constraint_rank':54,'direct_identity':'P²=sum quadratic(v)*originalPf8','nonzero_original_Pfaffians_used':len(seen),'quadratic_coefficient_monomials':sum(len(e['coefficient_quadratic'])for e in case['coefficients']),'all_original_QQ_coefficients_verified':True,'P_unit_candidate_contradiction':'AllPf8 vanish forrank6, henceP²0, contradictingPunit.','AS_classes_per_sign':0});print('PASS_ENTIRE_CLOSED_PM1_DIRECT_ORIGINAL_P_SQUARED',lam,'SECONDS',time.monotonic()-start,flush=True)
report={'status':'PASS_ENTIRE_LAMBDA_PM1_AS_LOCUS_EMPTY','scope':'ENTIRE canonical formIII closed projections Q=bc+a²+ac and Q=bc+a²−ac: direct original QQ P²-in-Pf8 identities exclude all P-unit rank6 scalarcyclic candidates, hence no AS4 for either Nakayama sign. Other formIII values/global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'cases':results,'CAS_required_for_this_replay':False,'finite_field_arithmetic_required':False,'opposite_scalar_Nakayama_sign':'Original rational identities and full kernel transfer by Gaussian conjugation','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['No complete formIII parameter classification.','General forms/other strata, global coverage and independent audits remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+chr(10));print('PASS_BOTH_ENTIRE_FORM_III_LAMBDA_PM1_NO_AS4_DIRECT_QQ',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(source);print('DIRECT_CANONICAL_PM1_INPUT_BYTES',ip.stat().st_size)
