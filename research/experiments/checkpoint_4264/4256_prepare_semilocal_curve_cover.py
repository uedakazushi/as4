from pathlib import Path
import json,hashlib,textwrap
slug='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_closed_AS_open_minor_cover';parent675='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_constructed_Koszul';parent676='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_effective_closed_constructed_AS_open';pins={'parent_input':'research_inputs/'+parent675+'.json','parent_verifier':'code/verify_'+parent675+'.py','parent_open_input':'research_inputs/'+parent676+'.json','parent_open_verifier':'code/verify_'+parent676+'.py','parent_open_certificate':'certificates/'+parent676+'_certificate.json','parent_open_proof':'research/proofs/'+parent676.upper()+'.tex','parent_n_factor_data':'research_inputs/'+parent676+'_n_factors.json','parent_q_factor_data':'research_inputs/'+parent676+'_q_factors.json','semilocal_helper':'code/apolar_semilocal_quadratic_filtration.py','remaining_n_data':'research_inputs/'+slug+'_remaining_n.json','smaller_q_data':'research_inputs/'+slug+'_smaller_q.json'}
Path(pins['remaining_n_data']).write_bytes(Path('work/4259_remaining_n_factors.json').read_bytes());Path(pins['smaller_q_data']).write_bytes(Path('work/4259_smaller_q_inventory.json').read_bytes())
for branch in ['rational','quadratic']:
 pins[branch+'_literal']='certificates/'+slug+'_'+branch+'_literal.json.gz';Path(pins[branch+'_literal']).write_bytes(Path('work/4258_'+branch+'_semilocal_literal.json.gz').read_bytes())
inp={'scope':'Enlarge the effective allclosed constructed xy=1 AS open from Omega degree128/27factors to degree9/8factors; no ambient exhaustion or remaining-special-value classification.','pinned_paths':list(pins),'expected_target_degrees':{'rational':156,'quadratic':201},'expected_rejected':{'rational':46,'quadratic':34},'expected_smaller_factor_count':8,'expected_smaller_degree':9}
for k,p in pins.items():inp[k]=p;inp[k+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
src=Path('work/4258_xy_one_broader_semilocal_run.py').read_text();src=src[:src.index("run_branch(__import__")];src=src.replace("ROOT/'work/4238_xy_one_closed_open_n_inventory.json'","ROOT/auditinp['parent_n_factor_data']")
start=src.index("    (ROOT/'work'/('4258_")
src=src[:start]+'''    literal={'points':[[enc4(c.a)+enc4(c.b)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'target_n_factors':[r['polynomial']for r in target]}
    expected=json.loads(gzip.decompress((ROOT/auditinp[branch+'_literal']).read_bytes()));assert literal==expected
    assert rejected==auditinp['expected_rejected'][branch] and targetG.degrees()[0]==auditinp['expected_target_degrees'][branch]
    remainingG=B.polynomial_one
    for rec in factors:
     if rec not in target:remainingG*=fmpq_mpoly(rec['polynomial'],B.context)
    assert targetG.gcd(remainingG).is_constant()
    report['all_literal_points_norms_and_targets_match']=True;report['target_and_remaining_factors_coprime']=True
    return report
'''
# Parent675 head preserves its own pinned input in newinp; new audit input is separate.
header='''from pathlib import Path
import json,hashlib,time,sys,ast,math,functools
import sympy as sp
from flint import fmpq_poly,fmpq
AUDIT_ROOT=Path(__file__).resolve().parents[1]
AUDIT_SLUG='''+repr(slug)+'''
auditstart=time.monotonic();auditip=AUDIT_ROOT/'research_inputs'/(AUDIT_SLUG+'.json');auditinp=json.loads(auditip.read_text())
for key in auditinp['pinned_paths']:assert hashlib.sha256((AUDIT_ROOT/auditinp[key]).read_bytes()).hexdigest()==auditinp[key+'_sha256']
'''
tail='''
reports=[run_branch(branch)for branch in ['rational','quadratic']]
old=json.loads((ROOT/auditinp['parent_n_factor_data']).read_text());remaining=json.loads(json.dumps(old))
for branch in remaining['records']:
 branch['factors']=[f for f in branch['factors']if not set(f['reasons'])<={'inverse_norm_absolute_numerator','inverse_norm_absolute_denominator','regular_inverse_norm_coefficient'}];branch['factor_count']=len(branch['factors']);branch['total_squarefree_degree']=sum(f['degree']for f in branch['factors'])
expected=json.loads((ROOT/auditinp['remaining_n_data']).read_text());assert remaining['records']==expected['records']
parent_source=(ROOT/auditinp['parent_open_verifier']).read_text();tree=ast.parse(parent_source);node=next(v for v in tree.body if isinstance(v,ast.FunctionDef)and v.name=='descend');ns={'time':time,'sp':sp,'math':math,'functools':functools,'fmpq_poly':fmpq_poly,'fmpq':fmpq,'actual':remaining};exec(compile(ast.get_source_segment(parent_source,node),'pinned_pure_resultant_descent_no_parent_tail','exec'),ns);small=ns['descend']();expectedq=json.loads((ROOT/auditinp['smaller_q_data']).read_text());assert small['factors']==expectedq['factors']and small['maps']==expectedq['n_to_q_factor_maps'];assert len(small['factors'])==8 and small['degree']==9 and small['point']==2
polynomial=lambda coeffs:fmpq_poly([fmpq(c)for c in coeffs])
def product(records):
 out=fmpq_poly([1])
 for rec in records:out*=polynomial(rec['coefficients'])
 return out
prior=json.loads((ROOT/auditinp['parent_q_factor_data']).read_text());oldOmega=product(prior['factors']);newOmega=product(small['factors']);assert oldOmega.degree()==128 and newOmega.degree()==9 and not oldOmega%newOmega and(oldOmega//newOmega).degree()==119 and newOmega(2)
for coeffs in [[0,1],[1,1],[fmpq(1,9),1],[fmpq(1,4),1],[25,1],[-1,0,1],[1,34,1]]:assert not newOmega%polynomial(coeffs)
report={'status':'PASS_SMALLER_EFFECTIVE_ALL_CLOSED_XY_ONE_CONSTRUCTED_AS_OPEN','scope':auditinp['scope'],'input_sha256':hashlib.sha256(auditip.read_bytes()).hexdigest(),'branches':reports,'removed_n_factor_count':19,'removed_n_degrees':[156,201],'remaining_n_factor_counts':[7,9],'remaining_n_degrees':[16,22],'old_q_factor_count':27,'old_Omega_degree':128,'new_q_factor_count':8,'new_Omega_degree':9,'removed_q_degree':119,'new_Omega_nonzero_at':2,'all_resultants_verified':16,'constructed_Punit_points':8,'constructed_classes_per_Nak_sign':4,'graded_automorphism_group':'Gm','ambient_exhaustion_proved':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-auditstart}
(ROOT/'certificates'/(AUDIT_SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(header+src+tail)
