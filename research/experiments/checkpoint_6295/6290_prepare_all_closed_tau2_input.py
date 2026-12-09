from pathlib import Path
import json,gzip,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_tau2_all_closed_AS_exclusion';old='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_tau2_open_and_global_extra_exclusion';base=json.load(open('research_inputs/'+old+'.json'));pins=dict(base['pinned_sha256']);parents=dict(base['parents']);dest=Path('research/experiments/checkpoint_6290');dest.mkdir(exist_ok=True)
assert json.load(open('work/6281_tau2_middle_third_positive.json'))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
for a in range(3):
 p=Path('work/6281_tau2_middle_third_positive.target'+str(a)+'.literal.json.gz');shutil.copy2(p,dest/p.name)
frame=json.load(open('work/6280_tau2_middle_collision_safe_frame.json'));trim={k:frame[k]for k in ['actual_source_combinations','free_Pw_indices','dependent_Pw_indices','minor_rows','binary_sha256']};(dest/'6290_middle_third_untrusted_source_combinations.json').write_text(json.dumps(trim,indent=2)+'\n')
names=['6275_tau2_two_necessity_frame_closed_domain_gcd.py','6273_tau2_last_global_linear_and_natural_split.py','6274_tau2_natural_original12_quadric_split.py','6276_tau2_reverse_original12_quadric_split.py','6277_tau2_last_quartic_exception_exact.py','6282_tau2_quadratic_exception_pipeline.py','6284_rebuild_exact_source_combination_frame.py'];sources=[]
def arc(p,scratch):
 raw=Path(p).read_bytes();data=gzip.decompress(raw)if str(p).endswith('.gz')else raw
 return {'archive':str(p),'scratch_name':scratch,'gzip':str(p).endswith('.gz'),'uncompressed_sha256':hashlib.sha256(data).hexdigest()}
for name in names:
 shutil.copy2('work/'+name,dest/name);sources.append(arc(dest/name,name))
sources.append(arc('research/experiments/checkpoint_6260/6258_tau2_fixed_plane_line_global_root_cover.py','6258_tau2_fixed_plane_line_global_root_cover.py'))
for name in [old,'scalar_quarter_two_point_balanced_nondeg_form_I_triple_cubic_all_closed_AS_exclusion','scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_minusone_all_closed_AS_exclusion','scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kplusone_curve_all_closed_exclusion']:
 for p in ['research_inputs/'+name+'.json','certificates/'+name+'_certificate.json']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
 parents['certificates/'+name+'_certificate.json']=json.load(open('certificates/'+name+'_certificate.json'))['status']
frames=[]
for label,builder,combo,origin,ncoords,n,nt,nrows,positive,negative,script,wfolder,wprefix,matrix in [
 ('closed_initial_second','6208_tau2_univariate_combined_matrix.py','research/experiments/checkpoint_6260/6261_tau2_repaired_initial_frame.json.gz',1665,12,1135,3,1360,'6262_tau2_initial_second_positive','6262_tau2_initial_second_negative','6212_tau2_initial_actual_negative.py','checkpoint_6279','6262_tau2_initial_second_positive','6261_tau2_repaired_initial_frame'),
 ('closed_middle_third','6230_tau2_nine_membership_matrix.py',str(dest/'6290_middle_third_untrusted_source_combinations.json'),1170,9,474,3,495,'6265_tau2_middle_second_positive','6265_tau2_middle_second_negative','6232_tau2_nine_actual_negative.py','checkpoint_6290','6281_tau2_middle_third_positive','6280_tau2_middle_collision_safe_frame'),
 ('closed_last_global','6240_tau2_six_membership_matrix.py','research/experiments/checkpoint_6279/6268_tau2_repaired_last_global_frame.json',810,6,124,1,126,'6269_tau2_last_global_positive','6269_tau2_last_global_negative','6242_tau2_six_actual_negative.py','checkpoint_6279','6269_tau2_last_global_positive','6268_tau2_repaired_last_global_frame')]:
 frames.append({'label':label,'source_builder':builder,'combinations_archive':combo,'actual_source_count':origin,'coordinate_count':ncoords,'combined_basis_size':n,'targets':nt,'all_rows':nrows,'positive_prefix':positive,'negative_prefix':negative,'negative_script':script,'integer_witnesses':['research/experiments/'+wfolder+'/'+wprefix+'.target'+str(a)+'.literal.json.gz'for a in range(nt)],'matrix_sha256':hashlib.sha256(Path('work/'+matrix+'.bin').read_bytes()).hexdigest()})
fibres=[]
for k,folder,prefix in [('-2','checkpoint_6260','6256_tau2_xzero'),('-1/2','checkpoint_6260','6257_tau2_yzero'),('3','checkpoint_6279','6270_tau2_k3'),('4','checkpoint_6279','6271_tau2_k4')]:
 fibres.append({'k':k,'prefix':prefix,'integer_witnesses':['research/experiments/'+folder+'/'+prefix+'_positive.target'+str(a)+'.literal.json.gz'for a in range(3)],'matrix_sha256':hashlib.sha256(Path('work/'+prefix+'_matrix.bin').read_bytes()).hexdigest()})
paths=['code/first_I_double_cubic_tau2_all_closed_exclusion.py','code/verify_'+slug+'.py','research/proofs/'+slug.upper()+'.tex']+[r['archive']for r in sources]+[r['combinations_archive']for r in frames]+[p for r in frames+fibres for p in r['integer_witnesses']]
for p in paths:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
for p,h in pins.items():assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
inp={'schema_version':1,'scope':'ENTIRE first-I double-root coefficient curve κ=r³ UNIT,x=(κ+2)/r,y=(2κ+1)/r²,t²=2: ALL closed coefficient values in the ORIGINAL globalN/selectedPunit/rank6 chart have NO targetASalgebra, bothNaks/allr andt rootchoices. Exact initial/middle/last two-frame gcd covers, naturalF5 originalQgeometry, four rational fixedfibres, allconjugate quadraticΦ6/Φ8 andquarticF4 exactQQblock solves, plusprovedκ±1/±i parents. OtherPzerocharts/remainingcoefficientsurface/fullAS4classification notasserted.','parents':parents,'open_parent_input':'research_inputs/'+old+'.json','additional_archive_sources':sources,'additional_global_frames':frames,'rational_fibres':fibres,'pinned_sha256':dict(sorted(pins.items())),'limitations':['Whole t²=2 curve only within specified ORIGINAL globalN/selectedPunit/rank6 chart.','Other selectedPzero charts and remaining double-root coefficient surface/fullAS4 classification remain open.','Independent audit, proof-assistant verification and novelty remain open.']}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n');print('PREPARED_WHOLE_TAU2_ALL_CLOSED_INPUT',len(pins),'pins',flush=True)
