from pathlib import Path
import json,hashlib,textwrap
slug='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_infinite_class_complete';base='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_';inp={'scope':'Entire firstI x=y0,t²7, bothscalarNak signs, fullprojectiveclassincludingf0','expected_Pone_length':36,'expected_norm_count':197,'finite_branch_auxiliary_discriminant_zero_requires_residue_replay':True};paths={'recognition_proof':'research/proofs/'+(base+'all_closed_AS_model_recognition').upper()+'.tex','recognition_certificate':'certificates/'+base+'all_closed_AS_model_recognition_certificate.json','family_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','quadric_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','filtration_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json','filtration_helper':'code/apolar_native_quadratic_filtration.py','arithmetic_helper':'code/exact_gaussian_multivariate_function.py','necessity_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_T_AXIS_ALL_CLOSED_AS_THREE_LINEAR_NECESSITIES.tex'}
for k,path in paths.items():inp[k]=path;inp[k+'_sha256']=hashlib.sha256(Path(path).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
s=Path('work/4110_u_seven_exact_setup.py').read_text().replace('branch=int(sys.argv[1])if len(sys.argv)>1 else 0;','').replace("D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","D=json.load(open(ROOT/inp['family_input']))").replace('C=[[zero]*12','class_f=f;class_w=w;class_e=e\nC=[[zero]*12',1)
a=Path('work/4110_u_seven_auxiliary_quadratic.py').read_text();a=a[a.index('zero_m='):a.index("rep={'status'")]
c=Path('work/4110_u_seven_exact_filtration.py').read_text();c=c[c.index("print('AUXILIARY_POINT_DISCRIMINANT_ZERO'"):c.index('def enc8')].replace("ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))","ref=json.load(open(ROOT/inp['filtration_input']))")
tail='''
assert len(norms)==inp['expected_norm_count']==197
assert not P+class_e*(t*class_f+class_w)*(t*(2*t*t-5)*class_f-(t*t+2)*class_w)
assert not P-(9*class_e if branch==0 else-432*class_e/7)
assert not class_f if branch==0 else not(t*class_w+1)
for word in itertools.product(range(4),repeat=4):
 lw=word[1:]+word[:1]
 assert not W[4*word[0]+word[1]][4*word[2]+word[3]]+im*W[4*lw[0]+lw[1]][4*lw[2]+lw[3]]
frame_minus=[[(-val if j>=6 else val)for j,val in enumerate(row)]for row in frame]
Rminus=[[sum((frame_minus[i][j]*C[j][kk]for j in range(12)),F.zero)for kk in range(6)]for i in range(16)]
assert all(Rminus[4*i+j][kk]==R[4*j+i][kk]for i in range(4)for j in range(4)for kk in range(6))
residue_report=None
if not Q.square:
 fp=[[c.a for c in row]for row in points];fs={int(j):[fp[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};res=certify([c.a for c in wd],F,sampleF,prime,fs,fp,table,int(ref['full']));rnorm=res.pop('pivot_norms');assert len(rnorm)==197
 residue_report={'status':'PASS_DIRECT_COEFFICIENT_FIELD_RESIDUE_KOSZUL_CERTIFICATE','norm_count':197,'points':[list(map(enc4,row))for row in fp],'norms':list(map(enc4,rnorm))}
assert (not Q.square)==(branch==1)
import gzip,hashlib
def enc8(c):return[enc4(c.a),enc4(c.b)]
lpath=ROOT/'certificates'/(SLUG+'_branch'+str(branch)+'_literal.json.gz');lit={'scope':'u7 f0orfinitebranch, flexiblepointplane andcommonnormalizationa+d; coefficientsrecursive8component','points':[[enc8(c)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':eb(pn),'direct_residue_certificate':residue_report};lpath.write_bytes(gzip.compress(json.dumps(lit,separators=(',',':')).encode(),mtime=0))
branch_report={'branch':branch,'status':'PASS_EXACT_U_SEVEN_FIXED_BRANCH_KOSZUL','norm_count':197,'auxiliary_discriminant_zero':not bool(Q.square),'direct_field_residue_replayed':residue_report is not None,'original_cyclic256':True,'opposite_R_wordtranspose':True,'Pfactor_identity':True,'class_invariant':'[0:1]'if branch==0 else'[1:-1]','literal_data':str(lpath.relative_to(ROOT)),'literal_sha256':hashlib.sha256(lpath.read_bytes()).hexdigest(),'seconds':time.monotonic()-begin};print(branch_report['status'],branch,branch_report['seconds'],flush=True)
'''
casecode=s+'\n'+a+'\n'+c+'\n'+tail
cas=Path('work/4110_u_seven_original_Pone.py').read_text();cas=cas[cas.index('st=time.monotonic()'):].replace('st=time.monotonic();','cas_start=time.monotonic();').replace("open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json')","open(ROOT/inp['family_input'])").replace("open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json')","open(ROOT/inp['quadric_input'])").replace('work/4110_u_seven_original_Pone.sing','work/'+slug+'_Pone.sing');cas=cas[:cas.index("Path('work/4110_u_seven_original_Pone.json')")]+"assert 'EXACT_U_SEVEN_DIM=0\\n'in run.stdout and'EXACT_U_SEVEN_LENGTH=36\\n'in run.stdout\ncas_seconds=time.monotonic()-cas_start\n"
head="from pathlib import Path\nimport json,hashlib,time,sys\nROOT=Path(__file__).resolve().parents[1];SLUG="+repr(slug)+";start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())\nfor key in "+repr(list(paths))+":assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']\nsys.path.insert(0,str(ROOT/'code'))\n"
head+='\ndef verify_branch(branch):\n'+textwrap.indent(casecode,'    ')+'\n    return branch_report\n'
head+='\ndef verify_original_Pone():\n'+textwrap.indent('from pathlib import Path\nimport json,itertools,functools,os,subprocess,time\nfrom flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly\n'+cas,'    ')+'\n    return cas_seconds\n'
head+="\nreports=[verify_branch(branch)for branch in [0,1]]\ncas_seconds=verify_original_Pone()\nreport={'status':'PASS_U_SEVEN_FULL_PROJECTIVE_CLASS_COMPLETE','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'branches':reports,'strict_QQsqrt7_Pone_length':36,'projective_original_candidates':12,'all12_Koszul_AS':True,'projective_scheme_reduced':True,'iso_classes_per_scalar_Nak_sign':2,'total_stratum_AS_iso_classes':4,'graded_automorphism_group':'Gm','class_invariants':['[0:1]','[1:-1]'],'auxiliary_nilpotent_residue_independently_verified':True,'all_closed_t_axis_AS_classification_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}\n(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)\n";Path('code','verify_'+slug+'.py').write_text(head)
