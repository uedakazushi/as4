"""A conditional model-plane obstruction on the original discriminant curve.

The six plane equations are HYPOTHESES. No claim of their necessity or of
coverage of the original discriminant curve is made. Replay original global
necessities and a six-term homogeneous polynomial identity, without CAS.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_model_plane_obstruction'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['strict_cubic_verifier','strict_cubic_input','quartic_input','quartic_bundle','exceptional_dependency']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['exceptional_dependency']).read_text())['status']=='PASS_COMPLETE_THREE_ORIGINAL_ETA1_EXCEPTIONAL_AS_FIBERS'
cp=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation_certificate.json';previous=cp.read_bytes()
try:v=runpy.run_path(str(ROOT/literal['strict_cubic_verifier']))
finally:cp.write_bytes(previous)
base=v['v'];ctx=base['ctx'];g=ctx.gens();K=base['K'];raw=[p for ix,p in base['native']['sources']]
with gzip.open(ROOT/literal['quartic_bundle'],'rt')as stream:witness=json.load(stream)
assert witness['quartic_Pf_source_common_eta_power']==K
assert witness['quartic_Pf_source_normalizations']==[[ep,str(lc)]for ep,lc in base['normal']]
Z=[];F=[]
def origin(n):
 if n['origin']=='original_Pf':return base['rsource'][n['source']],base['fsource'][n['source']]
 i,j=n['parents'];a=fmpq_mpoly(n['first_multiplier'],ctx);b=fmpq_mpoly(n['second_multiplier'],ctx);return a*Z[i]+b*Z[j],a*F[i]+b*F[j]
for i,n in enumerate(witness['quartic_source_basis_DAG']):
 z,f=origin(n)
 for j,p in n['reductions']:assert 0<=j<i;q=fmpq_mpoly(p,ctx);z=z-q*Z[j];f=f-q*F[j]
 co=fmpq(n['monic_divisor']);z=z/co;f=f/co;assert z and z.leading_coefficient()==1
 assert ctx.from_dict({m:c for m,c in f.to_dict().items()if m[11]==0})==g[-1]**K*z;Z.append(z);F.append(f)
extra={}
for a in [1,5]:
 n=witness['selected_quartic_equations'][a];z,f=origin(n['derivation'])
 for j,p in n['derivation']['reductions']:q=fmpq_mpoly(p,ctx);z=z-q*Z[j];f=f-q*F[j]
 p=fmpq_mpoly(n['divided_equation'],ctx);assert not z and n['u11_valuation']==1 and n['compact_degree']==4
 assert f==fmpq(n['removed_rational_leading_coefficient'])*g[11]*g[-1]**n['removed_eta_power']*p;extra[a]=p
print('FRESH_ORIGINAL_TWO_GLOBAL_QUARTIC_NECESSITIES_PASS',len(Z),time.monotonic()-start,flush=True)
def discriminant(p):
 d={}
 for m,c in p.to_dict().items():
  mon=m[:12]+(int(m[-2]+2*m[-1]),0);d[mon]=d.get(mon,fmpq(0))+c/fmpq(4)**int(m[-1])
 return ctx.from_dict(d)
S=g[11];xi=g[-2];subs=list(g);subs[9]=-xi*S/2;subs[3]=g[5]
subs[1]=g[10]-(3-xi)*subs[9]-(xi**2/2+2*xi)*S
subs[4]=g[10]-2*subs[9]-(xi+xi**2/4)*S
subs[7]=g[10]+2*subs[9]+3*xi*S
subs[8]=(xi-3)*subs[9]+(xi**2/2-3*xi)*S
Craw=base['decode'](v['witness']['expected_cubic']).p
answer=ctx.constant(0)
for rec in literal['identity_parts']:
 descriptor=rec['descriptor'];kind,*args=descriptor['source']
 if kind=='original_Pf':p=raw[args[0]]
 elif kind=='global_cubic_times_variable':assert args==[54,11];p=Craw*S
 else:assert kind=='proved_extra_quartic_from616';p=extra[args[0]]
 p=discriminant(p);power=descriptor['xi_power_removed'];assert not descriptor['xi_minus2_power_removed']and not descriptor['xi_plus2_power_removed']
 if power:
  q,remainder=divmod(p,xi**power);assert not remainder;p=q
 p=p*fmpq(descriptor['rational_scale']);assert all(sum(m[:12])==4 for m in p.monoms())
 coefficient=fmpq_mpoly(rec['cleared_coefficient'],ctx);assert all(not any(m[:12])and m[-1]==0 for m in coefficient.monoms())
 answer+=coefficient*p.compose(*subs)
P=discriminant(base['native']['SS']).compose(*subs);assert answer==(xi-2)*S*P
assert all(sum(m[:12])==4 and m[-1]==0 for m in answer.monoms())
report={'status':'PASS_CONDITIONAL_DISCRIMINANT_MODEL_SIX_PLANE_OBSTRUCTION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'global_quartic_ancestors_replayed':len(Z),'global_quartic_necessities_replayed':[1,5],'homogeneous_identity_terms':len(literal['identity_parts']),'identity':'(xi-2)*S*P_restricted=sum six parameter-polynomial multiples of restricted original necessities','plane_hypotheses':6,'necessity_of_plane_hypotheses_proved':False,'all_discriminant_curve_candidates_classified':False,'parameter_units':['xi','eta'],'P_unit_used_only_for_conclusion':True,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
