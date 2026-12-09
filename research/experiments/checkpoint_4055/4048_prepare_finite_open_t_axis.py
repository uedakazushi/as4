from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry';parent='scalar_quarter_two_point_balanced_nondeg_form_I_generic_t_axis_complete';r=Path('.');a=json.load(open('work/4042_t_axis_filtration_norm_inventory.json'));b=json.load(open('work/4045_t_axis_exceptions_u.json'))
inp={'scope':'Effective nonempty closed t-axis AS/exhaustion open, plus allclosed constructed candidate normalizer orbits only; no allclosed AS/exhaustion','expected_pivot_norm_count':197,'expected_n_factor_coefficients':list(a['irreducible_factors'].values()),'u_factor_coefficients':list(b['u_factors'].values()),'n_factor_to_u_factor_keys':[v['u_factors']for v in b['details']],'u_factor_keys':list(b['u_factors']),'t3_exact_nonzero':True}
paths={'parent_input':'research_inputs/'+parent+'.json','parent_certificate':'certificates/'+parent+'_certificate.json','parent_proof':'research/proofs/'+parent.upper()+'.tex','parent_verifier':'code/verify_'+parent+'.py','family_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','filtration_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json','filtration_helper':'code/apolar_native_quadratic_filtration.py','arithmetic_helper':'code/exact_gaussian_multivariate_function.py','normalizer_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex'}
for k,v in paths.items():inp[k]=v;inp[k+'_sha256']=hashlib.sha256(Path(v).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
head="""\"\"\"Exact effective finite t-axis AS open and allclosed constructed candidate geometry.\"\"\"
from pathlib import Path
import json,hashlib,time,sys
ROOT=Path(__file__).resolve().parents[1]
SLUG='SLUGVALUE'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in KEYSVALUE:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
sys.path.insert(0,str(ROOT/'code'))
# Replay the parent's fresh positive minors without executing its certificate-writing tail.
parent_src=(ROOT/inp['parent_verifier']).read_text().split('# Reconstruct the h=1 curve')[0]
parent_ns={'__file__':str(ROOT/inp['parent_verifier'])};exec(compile(parent_src,'parent_positive_minor_replay','exec'),parent_ns)
""".replace('SLUGVALUE',slug).replace('KEYSVALUE',repr(list(paths)))
s=Path('work/4039_t_axis_exact_setup.py').read_text().replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","D=json.load(open(ROOT/inp['family_input']))")
s=s[:s.index("def eb(c):")]+s[s.index("def eb(c):"):]
aux=Path('work/4040_t_axis_auxiliary_quadratic.py').read_text();aux=aux[aux.index('zero_m='):aux.index("rep={'status'")]
cyc=Path('work/4041_t_axis_exact_filtration.py').read_text();cyc=cyc[cyc.index('qroots='):cyc.index('def enc8')].replace("ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))","ref=json.load(open(ROOT/inp['filtration_input']))")
Path('code','verify_'+slug+'.py').write_text(head+s+'\n'+aux+'\n'+cyc+'\n'+Path('work/4048_verifier_tail.py').read_text())
print('PREPARED',slug)
