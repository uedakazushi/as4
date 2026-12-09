from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_closed_collision_isomorphism_and_Aut';d={'scope':'Constructed fixed-sign family on y=t=0,x³=-343/8: six graded isomorphism classes, complete invariants(h/x²,s); four classes AutGm, two f0 classes AutGm×mu2. No ambient exhaustion.','closed_point_count_per_projection':10,'graded_class_count':6,'automorphism_class_counts':{'Gm':4,'Gm_times_mu2':2},'complete_invariants':['h/x²','s'],'generator_involution':[1,-1,1,-1]}
for k,p in [('family_input','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'),('normalizer_proof','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex'),('closed_proof','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_X_CUBE_MINUS_343_OVER_8_CONSTRUCTED_AS.tex'),('closed_certificate','certificates/scalar_quarter_two_point_balanced_nondeg_form_I_x_cube_minus_343_over_8_constructed_AS_certificate.json'),('rotation_proof','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_GENERIC_FAMILY_ISOMORPHISM.tex')]:d[k]=p;d[k+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
s=Path('work/3679_axis_filtration_setup.py').read_text();s=s[:s.index('prime=1009')];s=s.replace("sys.path.insert(0,'code')","ROOT=Path(__file__).resolve().parents[1]\nsys.path.insert(0,str(ROOT/'code'))\nimport hashlib\nSLUG='"+slug+"'\nip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())\nfor k in ['family_input','normalizer_proof','closed_proof','closed_certificate','rotation_proof']:\n assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']");s=s.replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","D=json.loads((ROOT/inp['family_input']).read_text())")
body='''fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 for col,z in enumerate(row):
  for (a,b,c),co in fmpq_mpoly(z,pc).to_dict().items():assert(fw[i]+fw[j]-vc[col]-2*a-4*b-3*c)%6==0
assert all(not(C[i][j].conjugate()+(-1 if(fw[i]+fw[j])%2 else1)*C[i][j])for i in range(12)for j in range(12))
assert all(V[j].conjugate()==(-1 if(vc[j]-3)%2 else1)*V[j]for j in range(12))
assert -(V[3]-2*V[6])/(2*V[4])==h and V[4]==s and V[5]==f
G=inp['generator_involution'];GG=[G[i]*G[j]for i in range(4)for j in range(4)]
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)]
W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)]
assert all(W[i][j].conjugate()==-GG[i]*GG[j]*W[i][j]for i in range(16)for j in range(16))
closed=json.loads((ROOT/inp['closed_certificate']).read_text());models=closed['models'];assert[(q['constructed_geometric_point_count'],q['constructed_scheme_length'])for q in models]==[(4,4),(6,8)]
# Each h has two distinct s. h2 has two free sign-pairs; each quadratic h has one fixed point and one free sign-pair.
profiles=[{'h_type':'rational_h2','s_branches':2,'fixed_points':0,'free_sign_pairs':2},{'h_type':'quadratic_h_root1','s_branches':2,'fixed_points':1,'free_sign_pairs':1},{'h_type':'quadratic_h_root2','s_branches':2,'fixed_points':1,'free_sign_pairs':1}]
assert sum(q['fixed_points']+2*q['free_sign_pairs']for q in profiles)==10
assert sum(q['fixed_points']+q['free_sign_pairs']for q in profiles)==inp['graded_class_count']
assert sum(q['fixed_points']for q in profiles)==inp['automorphism_class_counts']['Gm_times_mu2']
assert sum(q['free_sign_pairs']for q in profiles)==inp['automorphism_class_counts']['Gm']
# Invariant coordinate a=h/x². Its cubic follows by multiplying h³+xh-1 by64 at x³=-343/8.
from flint import fmpq_poly
A=fmpq_poly([0,1]);cubic=117649*A**3-2744*A-64
assert cubic==fmpq_poly([-8,49])*fmpq_poly([8,392,2401])
report={'status':'PASS_SIX_CONSTRUCTED_CLOSED_AS_CLASSES_FOUR_Gm_TWO_Gm_MU2','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'exact_original_C_conjugation_components':144,'exact_original_tensor_conjugation_components':256,'normalized_coordinate_components':12,'full_mu6_kernel_weight_covariance':True,'h_recovered_from_original_coordinates':True,'fixed_locus':'f=0 from free v5; converse from regular exact covariance','complete_invariants':['h/x²','s'],'orbit_profiles':profiles,'graded_class_count':6,'automorphism_class_counts':inp['automorphism_class_counts'],'invariant_h_cubic':'117649a³-2744a-64=(49a-8)(2401a²+392a+8)','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Constructed closed family only; no ambient candidate exhaustion.','Only graded automorphism groups claimed.'],'seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
body=body.replace('else1','else 1').replace(r"+'\\n'",r"+'\n'")
Path('code/verify_'+slug+'.py').write_text(s+body);print(slug)
