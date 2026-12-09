from pathlib import Path
import json,gzip,hashlib,textwrap
slug='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_constructed_Koszul';pins={'family_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','family_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_GENERIC_THREE_PARAMETER_AS_FAMILY.tex','old_filtration_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry.json','filtration_helper':'code/apolar_native_quadratic_filtration.py','arithmetic_helper':'code/exact_gaussian_multivariate_function.py','normalizer_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex','plane_necessity_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_T_ZERO_PLANE_FINITE_NECESSITY_EXCEPTIONS.tex'}
old=json.load(open(pins['old_filtration_input']));pins['filtration_table']=old['filtration_input']
for branch in ['rational','quadratic']:
 key=branch+'_literal';pins[key]='certificates/'+slug+'_'+branch+'_literal.json.gz';Path(pins[key]).write_bytes(Path('work/4224_'+branch+'_Koszul_literal.json.gz').read_bytes())
params=json.load(open('work/4223_xy_one_quadratic_parameterizations.json'))['records'];inp={'scope':'Generic xy=1 constructed locus only: eight reduced Punit constructed Koszul AS points, four constructed isomorphism classes per fixed generic net and Nak sign; ambient exhaustion and allclosed AS sufficiency remain open.','pinned_paths':list(pins),'parameterizations':params,'expected_samples':{'rational':[1009,9,439,221],'quadratic':[1009,2,439,239]}}
for k,p in pins.items():inp[k]=p;inp[k+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
s=Path('work/4224_xy_one_constructed_Koszul.py').read_text();s=s[:s.index("report={'status'")];s=s.replace("ROOT=Path('.');begin=time.monotonic();branch=sys.argv[1];","begin=time.monotonic();");s=s.replace("rows=json.load(open('work/4223_xy_one_quadratic_parameterizations.json'))['records']","rows=newinp['parameterizations']");s=s.replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","D=json.loads((ROOT/newinp['family_input']).read_text())");s=s.replace("inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry.json'))","inp=json.loads((ROOT/newinp['old_filtration_input']).read_text())")
s=s.replace("assert initpf(tuple(range(6)))","assert initpf(tuple(range(6)))\nfor i,j in itertools.combinations(range(6,12),2):assert not initpf(tuple(range(6))+(i,j))")
s+='''
assert [prime,nm,dm,em]==newinp['expected_samples'][branch]
literal={'points':[[enc4(c.a)+enc4(c.b)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms]}
expected=json.loads(gzip.decompress((ROOT/newinp[branch+'_literal']).read_bytes()));assert literal==expected
return {'branch':branch,'all_original_border_Pfaffians_zero':15,'all_original_cyclic_coefficients_verified':256,'filtration':result,'norm_count':len(norms),'all_literal_points_and_norms_match':True,'seconds':time.monotonic()-begin}
'''
head='''"""Exact generic constructed branches on xy=1; no ambient exhaustion claim."""
from pathlib import Path
import json,hashlib,time
ROOT=Path(__file__).resolve().parents[1]
SLUG='''+repr(slug)+'''
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');newinp=json.loads(ip.read_text())
for k in newinp['pinned_paths']:assert hashlib.sha256((ROOT/newinp[k]).read_bytes()).hexdigest()==newinp[k+'_sha256']
def run_branch(branch):
'''
end='''
reports=[run_branch(branch)for branch in ['rational','quadratic']]
report={'status':'PASS_GENERIC_XY_ONE_EIGHT_CONSTRUCTED_KOSZUL_AS_POINTS','scope':newinp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'branches':reports,'constructed_Punit_points_per_fixed_generic_projection':8,'constructed_isomorphism_classes_per_Nak_sign':4,'generic_graded_automorphism_group':'Gm','ambient_candidate_exhaustion_proved':False,'allclosed_AS_sufficiency_proved':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(head+textwrap.indent(s,'    ')+end)
print(slug)
