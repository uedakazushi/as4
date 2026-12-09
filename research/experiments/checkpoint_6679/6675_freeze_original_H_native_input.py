from pathlib import Path
import gzip,hashlib,json,shutil,struct
root=Path.cwd();dest=Path('research/experiments/checkpoint_6675');dest.mkdir(exist_ok=True)
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_H_all_closed_AS_exclusion'
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
pins={};parents={}
slugs=['scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_'+s for s in ['closed_flat_six_exclusion','generic_three_linear_necessity','kplusone_curve_all_closed_exclusion','tau2_all_closed_AS_exclusion','tau4_all_closed_AS_exclusion','conditional_marker_exclusion','ktwo_closed_three_linear_necessity']]
for s in slugs:
 ip='research_inputs/'+s+'.json';data=json.load(open(ip));pins.update(data.get('pinned_sha256',{}));pins[ip]=sha(ip)
 cp='certificates/'+s+'_certificate.json';parents[cp]=json.load(open(cp))['status'];pins[cp]=sha(cp)
archive=[]
def source(name):
 p=Path('work')/name;target=dest/name;shutil.copy2(p,target);entry={'scratch_name':name,'archive':str(target),'gzip':False,'uncompressed_sha256':sha(p)};archive.append(entry);pins[str(target)]=sha(target)
for name in ['6594_original_nine_flat_B_targets.py','6602_all_original_Pf_on_general_nine_B_source.py','6607_original_nine_B_on_H_source.py','6611_H_complete_unit_primitive_prefix.cpp','6676_serial_H_open_chart_unit_prefix.cpp','6635_original_twelve_H_three_PL_source.py','6642_original_H_chart_point_PL_sources.py','6657_H_PB_four_exception_sources.py','6462_fixed_actual_frame_and_negative.py','6656_H_PB_actual_closed_domain.py','6628_old_original_L_domains_on_H.py','6671_H_original_L_closed_domains.py','6673_original_first_I_global_kernel_binding.py','6674_rebuild_original_H_sources.py','6677_extract_bare_H_residual.py']:
 source(name)
prefix_def=[('work/6607_original_nine_H_allPf_B_source.bin','work/6634_full_H_inherit_258','seven','6614_H_708_parallel_unit_prefix_pivots.txt'),('work/6635_original_twelve_H_PL_source.bin','work/6636_original_twelve_H_unit_prefix','seven',None),('work/6636_original_twelve_H_unit_prefix_residual.bin','work/6638_original_twelve_H_unit_prefix_stage2','seven',None),('work/6638_original_twelve_H_unit_prefix_stage2_residual.bin','work/6641_original_twelve_H_open_chart_stage3','nine',None),('work/6641_original_twelve_H_open_chart_stage3_residual.bin','work/6646_original_twelve_H_open_chart_stage4','nine',None),('work/6646_original_twelve_H_open_chart_stage4_residual.bin','work/6654_original_twelve_H_open_chart_stage5','nine',None)]
for label in ['minus_two','minus_half']:
 prefix_def.extend([('work/6642_H_PL_'+label+'_source.bin','work/6643_H_PL_'+label+'_prefix','seven',None),('work/6643_H_PL_'+label+'_prefix_residual.bin','work/6649_H_PL_'+label+'_stage2','seven',None)])
prefixes=[]
for raw,prefix,engine,pivot in prefix_def:
 d=json.load(open(prefix+'_report.json'));pivot=pivot or Path(prefix+'_pivots.txt').name;source(pivot)
 r={k:d[k]for k in ['unit_pivots','initial_sources','residual_sources','residual_rows','unit_factors','target_unit_scales']}
 r.update(source=raw,prefix=prefix,engine=engine,pivots=pivot,source_sha256=sha(raw),residual_sha256=sha(prefix+'_residual.bin'));prefixes.append(r)
frame_def=[('PB_generic_first','PB_generic','work/6614_H_708_parallel_unit_prefix_residual.bin','6615_H_original_PB_actual_frame.bin','6623_H_original_PB_integer_rows'),('PB_generic_second','PB_generic','work/6614_H_708_parallel_unit_prefix_residual.bin','6626_H_original_PB_actual_frame.bin','6629_alternative_H_original_PB_integer_rows'),('PB_generic_third','PB_generic','work/6634_full_H_inherit_258_residual.bin','6647_H_low_cost_bad_factor_actual_PB_frame.bin','6655_H_bad_factor_PB_integer_rows')]
for label in ['minus_two','minus_half','seven','minus_43_over_five']:
 frame_def.append(('PB_point_'+label,'PB_rational_point','work/6657_H_PB_'+label+'_source.bin','6658_H_PB_'+label+'_actual_frame.bin','6658_H_PB_'+label+'_integer_rows'))
frame_def.append(('PL_generic','PL_generic','work/6654_original_twelve_H_open_chart_stage5_residual.bin','6662_original_H_L_actual_frame.bin','6669_original_H_PL_integer_rows'))
for label in ['minus_two','minus_half']:
 frame_def.append(('PL_point_'+label,'PL_rational_point','work/6649_H_PL_'+label+'_stage2_residual.bin','6652_H_PL_'+label+'_actual_frame.bin','6660_H_PL_'+label+'_integer_rows'))
frames=[]
for id,kind,raw,matrix,prefix in frame_def:
 data=Path('work',matrix).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert magic==0x41533447 and nt==3;at=16;keys=list(struct.unpack_from('<'+'I'*(n+nt),data,at));at+=4*(n+nt);minor=list(struct.unpack_from('<'+'Q'*n,data,at));sel=id+'_fixed_selection.json';Path('work',sel).write_text(json.dumps({'selected_source_keys':keys[:n],'minor_word_rows':minor,'target_keys':keys[n:]},indent=2)+'\n');source(sel)
 report=json.load(open('work/'+prefix+'.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS';literals=[]
 for r in report['records']:
  path=Path(r['literal_path']);candidates=list(Path('research/experiments').glob('checkpoint_*/'+path.name));old=next((p for p in candidates if sha(p)==sha(path)),None)
  target=old or dest/path.name
  if old is None:shutil.copy2(path,target)
  pins[str(target)]=sha(target);literals.append(str(target))
 frames.append({'id':id,'kind':kind,'source':raw,'matrix':matrix,'selection':sel,'matrix_sha256':hashlib.sha256(data).hexdigest(),'proof_prefix':prefix,'integer_literals':literals,'target_keys':keys[n:],'sources':n,'all_word_rows':nr})
for p in ['code/first_I_double_cubic_H_closed_exclusion.py','code/verify_'+slug+'.py','code/scalar_quarter_parametric_unit_kernel.py','code/scalar_quarter_fixed_projection_kernel.py','code/verify_cy_three_commutators_reduction.py','code/verify_scalar_large_commutators.py','code/first_I_double_cubic_generic_necessity.py']:
 pins[p]=sha(p)
expected={}
for name in ['6594_original_nine_flat_B_source.bin','6602_original_nine_all495_Pf_flat_B_source.bin','6614_original_nine_H_708_B_source.bin','6607_original_nine_H_allPf_B_source.bin','6635_original_twelve_H_PL_source.bin']:expected[name]=sha(Path('work',name))
source(Path(__file__).name)
inp={'schema_version':1,'scope':'Every closed first-I double-root coefficient kappa=r^3,tau=T^2 on H=(kappa+5)*tau-6*kappa+6=0 with S=kappa*tau*(kappa^2-1)*(tau-4) nonzero. ALL original globalN/selectedPunit/rank6 AS candidates are excluded, both Nakayama signs and every root choice; original L and flat-six containment are PROVED, not assumed. Other coefficient points and Pzero charts remain open.','flat_six_parent_input':'research_inputs/'+slugs[0]+'.json','source_hydration_inputs':['research_inputs/'+slugs[5]+'.json','research_inputs/'+slugs[6]+'.json'],'parents':parents,'archive_sources':archive,'source_expected_hashes':expected,'unit_prefixes':prefixes,'bare708_residual_sha256':sha('work/6614_H_708_parallel_unit_prefix_residual.bin'),'frames':frames,'pinned_sha256':pins,'limitations':['Only the specified original selected-Punit/rank6 chart and H coefficient curve are covered.','Original L and fixed flat-six containment are not extra assumptions in the new conclusion.','Base excludes kappa0/plusminus1 and tau0/4. Tau2 and delta intersections use proved original exclusions.','No classification of other coefficients or Pzero charts, reducedness, candidate point count, full AS4, independent audit or novelty claim.','Verification uses exact source reconstruction, serial explicit-unit operations and all-row integer witnesses; no external CAS or FireFly.']}
for p,h in pins.items():assert sha(p)==h,('INPUT_PIN_CHANGED',p)
Path('research_inputs',slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
print('FROZEN_NEW_ORIGINAL_H_NATIVE_INPUT',len(pins),'pins',len(prefixes),'prefixes',len(frames),'actual frames',flush=True)
