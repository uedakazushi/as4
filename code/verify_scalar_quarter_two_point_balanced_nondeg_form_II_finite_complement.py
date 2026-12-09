"""Original generic-R AS recognition outside a checked finite parameter set.

Rebuild the original necessary equations and unit prefix via the pinned generic
verifier, freshly project raw cubic17 times v8, then verify all coefficients of
five replacement-frame identities. Coprime parameter multipliers leave only a
finite plane intersection. This does not classify that finite set or all AS4.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_finite_complement'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['generic_verifier','generic_input','generic_certificate','generic_proof','five_plane_verifier','five_plane_input','five_plane_certificate','five_plane_proof','witness_bundle','arithmetic_helper']:
 assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['five_plane_certificate']).read_text())['status']=='PASS_ALL_CLOSED_FIVE_PLANE_RECOGNITION_AND_H24_OPEN_AS_CLASSIFICATION'
cp=ROOT/literal['generic_certificate'];previous=cp.read_bytes()
try:f=runpy.run_path(str(ROOT/literal['generic_verifier']))
finally:cp.write_bytes(previous)
ctx=f['ctx'];g=f['g'];LP=f['LP'];dec=f['dec'];pw=f['pw'];selected=pw['initial_selected_source_indices']
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:w=json.load(st)
assert w['source_pool_index']==83 and pw['source_pool_descriptors'][83]=={'kind':'newraw17_times_variable','index':8}
assert w['old_source_pool_indices']==selected and w['replacement_old_local_index']==40
r=LP(f['raw17']*g[8])
for k,p in enumerate(f['pivots']):
 c=f['value'](r,p)
 if c:r=r-c*f['basis'][k]
assert not(r-dec(w['new_projected_record']))
print('FRESH_ORIGINAL_RAW17_V8_PROJECTED_FULL_LP_MATCH_PASS',time.monotonic()-start,flush=True)
pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0)
def coefficients(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(d)for m,d in dd.items()}
def native_parameter(p):return ctx.from_dict({(0,)*12+m:c for m,c in p.to_dict().items()})
ss=[coefficients(q.p)for q in f['projected'][:49]];ss[40]=coefficients(r.p);ts=[coefficients(q.p)for q in f['projected'][49:54]];hs=[];checked=0
assert len(w['flat_identities'])==5
for j,n in enumerate(w['flat_identities']):
 assert n['target']==j and n['replacement_old_local_index']==40 and n['new_source_pool_index']==83
 D=fmpq_mpoly(n['common_denominator_D'],pc);H=fmpq_mpoly(n['nonunit_multiplier_H'],pc);q,rem=divmod(D,H);assert not rem and LP(native_parameter(q)).unit()
 weights=[fmpq_mpoly(p,pc)for p in n['cleared_weights']];assert len(weights)==49
 answer={m:-D*p for m,p in ts[j].items()}
 for a,row in zip(weights,ss):
  if a:
   for m,p in row.items():answer[m]=answer.get(m,pz)+a*p
 assert all(not p for p in answer.values());checked+=len(answer);hs.append(H/H.leading_coefficient());print('FRESH_REPLACEMENT_FRAME_NATIVE_QQ_FULL_IDENTITY_PASS',j,len(answer),time.monotonic()-start,flush=True)
H30=hs[0];assert H30.total_degree()==30 and all(h==H30 for h in hs)
H24=f['global_H'];assert H24.total_degree()==24 and H24.gcd(H30).total_degree()==0
# Coprime polynomials in two variables have finite common affine zero set;
# affine Bezout bounds its number of distinct geometric points by 24*30.
report={'status':'PASS_ORIGINAL_GENERIC_R_AS_RECOGNITION_OUTSIDE_EXPLICIT_FINITE_SET','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'original_cubic_necessities':17,'original_quartic_necessities':13,'original_source_count':700,'fresh_unit_basis_rows':594,'fresh_old_projected_sources':49,'fresh_new_projected_source':'raw cubic17 times v8, pool83','fresh_original_projected_targets':7,'new_full_compact_flat_identities':5,'new_compact_coefficients_checked':checked,'old_multiplier_degree':24,'new_multiplier_degree':30,'old_new_multipliers_coprime':True,'unclassified_parameter_set':'V(H24,H30) intersect Spec R','unclassified_parameter_set_finite':True,'distinct_geometric_parameter_points_upper_bound':720,'plane_hypotheses_required':0,'fixed_projection_AS_classes_per_scalar_sign_on_proved_cover':2,'all_models_on_proved_cover':'B(x=xi/y,r=(xi+2t)/y), y^3=eta, t^2+xi*t+eta=0','graded_isomorphism':'(xprime,rprime)=(zeta^2*x,zeta^2*r), zeta^3=1','all_graded_automorphism_groups_on_proved_cover':'Gm','all_R_closed_original_AS_classified':False,'finite_remaining_parameter_set_classified':False,'global_AS4_classification_complete':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
