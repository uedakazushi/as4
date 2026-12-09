from pathlib import Path
import json,hashlib,datetime
slug='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_unit_complete';parent='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry';inp={'scope':'Entire original firstI x=y=0,t=±1 AS classification, each scalar Nak sign','expected_Pone_length':18,'expected_pivot_norms':197,'h1_branch_k':'1/2','h1_branch_U_square':'-3/2','principal_P':'27*U/4'}
paths={'parent_input':'research_inputs/'+parent+'.json','parent_certificate':'certificates/'+parent+'_certificate.json','parent_proof':'research/proofs/'+parent.upper()+'.tex','necessity_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_T_AXIS_ALL_CLOSED_AS_THREE_LINEAR_NECESSITIES.tex','necessity_certificate':'certificates/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_all_closed_AS_three_linear_necessities_certificate.json','family_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','quadric_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','filtration_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json','filtration_helper':'code/apolar_native_quadratic_filtration.py','arithmetic_helper':'code/exact_gaussian_multivariate_function.py'}
for key,path in paths.items():inp[key]=path;inp[key+'_sha256']=hashlib.sha256(Path(path).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
head="from pathlib import Path\nimport json,hashlib,time,sys\nROOT=Path(__file__).resolve().parents[1]\nSLUG="+repr(slug)+"\nip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())\nfor key in "+repr(list(paths))+":assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']\nsys.path.insert(0,str(ROOT/'code'))\n"
s=Path('work/4051_t_one_exact_setup.py').read_text().replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","D=json.load(open(ROOT/inp['family_input']))")
a=Path('work/4051_t_one_auxiliary_quadratic.py').read_text();a=a[a.index('zero_m='):a.index("rep={'status'")]
c=Path('work/4051_t_one_exact_filtration.py').read_text();c=c[c.index('for candidate_prime'):c.index('def enc8')].replace("ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))","ref=json.load(open(ROOT/inp['filtration_input']))")
tail="""
assert not P-27*e/4
assert len(norms)==inp['expected_pivot_norms']==197
for word in itertools.product(range(4),repeat=4):
 lw=word[1:]+word[:1]
 assert not W[4*word[0]+word[1]][4*word[2]+word[3]]+im*W[4*lw[0]+lw[1]][4*lw[2]+lw[3]]
# Isolated fresh QQ calculation of every original candidate, with no affine V11 chart.
"""
cas=Path('work/4053_t_one_original_Pone.py').read_text();cas=cas[cas.index('st=time.monotonic()'):];cas=cas.replace("st=time.monotonic();",'cas_start=time.monotonic();').replace("open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json')","open(ROOT/inp['family_input'])").replace("open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json')","open(ROOT/inp['quadric_input'])").replace('work/4053_t_one_original_Pone.sing',"work/"+slug+"_Pone.sing");cas=cas[:cas.index("Path('work/4053_t_one_original_Pone.json')")]+"assert 'EXACT_T_ONE_DIM=0\\n'in run.stdout and'EXACT_T_ONE_LENGTH=18\\n'in run.stdout\ncas_seconds=time.monotonic()-cas_start\n"
tail+="cas_namespace={'ROOT':ROOT,'inp':inp};exec(compile("+repr('from pathlib import Path\nimport json,itertools,functools,os,subprocess,time\nfrom flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly\n'+cas)+",'fresh_QQ_all_original_candidates','exec'),cas_namespace)\n"
tail+="""
import gzip
literal_path=ROOT/'certificates'/(SLUG+'_literal.json.gz')
def enc8(c):return[enc4(c.a),enc4(c.b)]
lit={'scope':'Fixed t=1,k=1/2,U²=-3/2; QQ(i) with two declared quadratic extensions and point extension','points':[[enc8(c)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':eb(pn)};literal_path.write_bytes(gzip.compress(json.dumps(lit,separators=(',',':')).encode(),mtime=0))
report={'status':'PASS_T_AXIS_T_SQUARED_ONE_COMPLETE_SIX_AS_POINTS_ONE_CLASS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'literal_data':str(literal_path.relative_to(ROOT)),'literal_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'exact_closed_Koszul_ideals':11,'pivot_norm_count':197,'principal_P':'27*U/4 with U²=-3/2','all_256_original_cyclic_identities':True,'strict_QQ_Pone_dimension':0,'strict_QQ_Pone_length':18,'projective_original_candidate_count':6,'all_six_Koszul_AS':True,'iso_classes_per_scalar_Nak_sign':1,'graded_automorphism_group':'Gm','covers_t_minus_one_by_known_t_sign_change':True,'cas_seconds':cas_namespace['cas_seconds'],'audit_status':'pending','novelty_status':'unsearched','all_closed_t_axis_classification_claim':False,'seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
"""
Path('code','verify_'+slug+'.py').write_text(head+s+'\n'+a+'\n'+c+'\n'+tail)
s=Path('.git/logs/refs/remotes/origin/main').read_text().splitlines()[-1].split('\t')[0];sha=s.split()[1];ts=int(s.rsplit(' ',2)[1]);at=datetime.datetime.fromtimestamp(ts,datetime.timezone.utc).isoformat().replace('+00:00','Z');p=Path('research/STATE.json');d=json.loads(p.read_text());d['last_checkpoint']['last_successful_push_at_utc']=at;d['migration_status']['remote_push']='success_main_'+sha[:8]+'_verified_'+at;p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n');print('ACTUAL_PUSH',sha,at)
