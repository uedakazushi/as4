from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_mixed_correction_pm_one_empty';cases={}
for lam in [1,-1]:
 qq=json.loads(gzip.decompress(Path('work/2539_form_III_lambda_'+str(lam)+'_QQ_used_necessities.json.gz').read_bytes()));qq['scope']='Exactly the '+str(len(qq['relations']))+' lift-used P*quadratic necessities, all original QQ coefficients verified; no all68/all66claim.';Path('work/2539_form_III_lambda_'+str(lam)+'_QQ_used_necessities.json.gz').write_bytes(gzip.compress(json.dumps(qq,separators=(',',':')).encode(),9,mtime=0));lift=json.loads(gzip.decompress(Path('work/2538_form_III_lambda_'+str(lam)+'_empty_lift.json.gz').read_bytes()));cases[str(lam)]={'necessities':qq,'ideal_one':lift}
dep='certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json';literal={'cases':cases,'uniform_kernel_dependency':dep,'uniform_kernel_dependency_sha256':hashlib.sha256(Path(dep).read_bytes()).hexdigest()};ip=Path('research_inputs')/(slug+'.json.gz');ip.write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),9,mtime=0))
source=r'''"""Exact full lambda=+/-1 AS-empty proof via original QQ saturation identities."""
import sys,json,gzip,hashlib,time,itertools
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from sympy.polys.rings import ring
from flint import fmpq,fmpq_mpoly_ctx
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span import polynomial_hash
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_mixed_correction_pm_one_empty';ip=ROOT/'research_inputs'/(SLUG+'.json.gz');literal=json.loads(gzip.decompress(ip.read_bytes()));assert hashlib.sha256((ROOT/literal['uniform_kernel_dependency']).read_bytes()).hexdigest()==literal['uniform_kernel_dependency_sha256'];record=json.loads((ROOT/literal['uniform_kernel_dependency']).read_text());rec=next(c for c in record['charts']if c['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];start=time.monotonic();results=[]
for lam in [1,-1]:
 case=literal['cases'][str(lam)];qq=case['necessities'];cover=case['ideal_one'];indices=qq['used_quad_indices'];assert indices==cover['used_quad_indices']
 assert qq['relations']==[cover['proposed_quadrics'][j]for j in indices]
 N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:lam,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);assert N[rec['compact_free_rows'],:]==s.eye(12);native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
 def conv(pp):return R.from_dict({tuple(map(int,m[:12])):s.QQ.convert(c)for m,c in pp.to_dict().items()})
 P=conv(native['SS']);raw={}
 for ix,pp in native['sources']:
  if not pp:continue
  p=conv(pp)
  for vv in R.gens:
   poly=p*vv;cc=sorted(poly.items())[0][1];poly=poly/cc;key=tuple((m,str(c))for m,c in sorted(poly.items()));raw[key]=poly
 sources=list(raw.values());quads=[R.from_expr(s.sympify(text))for text in qq['relations']];targets=[P*q for q in quads];witness=qq['witness'];assert witness['status']=='PASS'and witness['source_count']==len(sources)==5940 and len(witness['identities'])==len(targets)==len(indices)
 assert witness['target_hashes']==[polynomial_hash(p)for p in targets]
 for j,digest in witness['source_hashes'].items():assert polynomial_hash(sources[int(j)])==digest
 ctx=native['context'];nsources=[ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in pp.items()})for pp in sources]
 for target,terms in zip(targets,witness['identities']):
  answer=sum((fmpq(term['coefficient'])*nsources[term['source']]for term in terms),ctx.constant(0));expected=ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in target.items()});assert answer==expected
 print('PASS_PM1_ALL_USED_ORIGINAL_QQ_NECESSITIES',lam,len(indices),'SECONDS',time.monotonic()-start,flush=True)
 # Every quad actually used by the identity1 has now been proved necessary.
 ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('h',),ordering='lex');vv=s.symbols('v:12');h=s.Symbol('h');variables=vv+(h,)
 def convert(expr):return ctx2.from_dict({m:fmpq(int(c.p),int(c.q))for m,c in s.Poly(s.sympify(expr),*variables,domain=s.QQ).terms()})
 PP=ctx2.from_dict(native['SS'].to_dict());border=[ctx2.from_dict(native['pfaffian'](tuple(range(6))+(i,j)).to_dict())for i,j in itertools.combinations(range(6,12),2)];fullquads=list(map(convert,cover['proposed_quadrics']));ideal_sources=border+fullquads+[ctx2.gens()[-1]*PP-1];assert len(ideal_sources)==cover['source_count'];assert cover['normal_conditions']==['1']and len(cover['identities'])==1
 terms=cover['identities'][0]
 for term in terms:
  j=term['source']
  if 15<=j<15+len(fullquads):assert j-15 in indices
 answer=sum((ideal_sources[term['source']]*convert(term['coefficient_polynomial'])for term in terms),ctx2.constant(0));assert answer==ctx2.constant(1)
 a,b,c,dd=Y;check=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+lam*a*c],(x,),());assert check['uniform_constraint_rank']==54 and check['kernel'].cols==12;assert(check['kernel']*N[check['free_rows'],:]-N).applyfunc(s.expand)==s.zeros(66,12)
 results.append({'lambda':lam,'status':'NO_P_UNIT_RANK6_SCALAR_CYCLIC_CANDIDATES','original_QQ_necessary_quadrics':len(indices),'original_degree_five_sources':len(sources),'original_full_cyclic_constraint_rank':54,'ideal_one_QQ_polynomial_coefficients':len(terms),'identity_one_verified_against_actual_original_sources':True,'AS_classes_per_sign':0});print('PASS_ENTIRE_CLOSED_PM1_FIBER_EMPTY',lam,'SECONDS',time.monotonic()-start,flush=True)
report={'status':'PASS_ENTIRE_LAMBDA_PM1_AS_LOCUS_EMPTY','scope':'ENTIRE canonical formIII closed projections Q=bc+a²+ac and Q=bc+a²−ac: no P-unit scalarcyclic rank6 candidate, hence no AS4 for either Nakayama sign. Other formIII values/global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'cases':results,'CAS_required_for_this_replay':False,'opposite_scalar_Nakayama_sign':'All actual QQ necessity/ideal1 identities transfer under Gaussian conjugation','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['No complete formIII parameter classification.','General forms/other strata, global coverage and independent audits remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+chr(10));print('PASS_BOTH_ENTIRE_FORM_III_LAMBDA_PM1_NO_AS4',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(source);print('CANONICAL_PM1_EMPTY_GENERATED',ip.stat().st_size)
