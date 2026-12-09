from pathlib import Path
import json,gzip,hashlib
ROOT=Path.cwd();slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_r2_all_closed_AS_exclusion'
def read(path):return json.load(gzip.open(path,'rt'))if str(path).endswith('.gz')else json.load(open(path))
archive1=ROOT/'research/experiments/checkpoint_5752';archive2=ROOT/'research/experiments/checkpoint_5778';manifest=read(archive1/'literal_witness_chunks_manifest.json')+read(archive2/'extra_literal_manifest.json');maps={v['work_path']:v.get('archived_path',v.get('archive'))for v in manifest}
groups={}
for kind in ['large','small','kernel','extra']:
 p=read('work/5743_'+kind+'_numerator_proposal.json');groups[kind]={'D_coefficients':p['D_coefficients'],'max_numerator_degree':p['max_numerator_degree'],'chunks':[maps[v['path']]for v in p['chunks']]}
literal={'chunk_sets':groups,'five_initial_rows':read('work/5722_double_tau_linear_RR.json')['linear_forms'],'regular5L':read('work/5760_regular_five_linear_space.json'),'simple_plane':read('work/5730_double_r2_simple_plane.json'),'original_source_columns':read('work/5670_double_point_witnesses/tau9.json.gz')['selected_source_columns'],'extra_source':read('work/5751_extra_source_column.json'),'first_closed_ranks':read('work/5749_large_denominator_positive_rank.json'),'small_selection':read('work/5733_double_tau_small_selection.json'),'small_kernel_selection':{'monomial_rows':read('work/5733_double_tau_small_selection.json')['selected_monomial_rows']},'second_closed_exception_set':read('work/5761_second_linear_closed_exception_factors.json'),'second_closed_ranks':read('work/5762_second_linear_closed_positive_rank.json'),'tau81':{'model':read('work/5765_tau81over8_closed_model.json'),'lifts':read('work/5769_tau81over8_linear_lifts_witness.json.gz'),'plane_profile':read('work/5767_tau81over8_plane_membership_profile.json')},'plane_conics':read('work/5754_simple_plane_original_quadrics_and_flatness.json'),'plane_aux_membership':read('work/5759_plane_all_closed_conic_necessity.json'),'tau2':{'first_linear':read('work/5770_tau2_original_three_linear_witness.json.gz'),'iteration':read('work/5773_tau2_iterated_linear_witness.json.gz'),'RUR':read('work/5775_tau2_six_candidate_RUR.json'),'growth':read('work/5779_tau2_extra_two_growth.json')}}
# Strip construction-only fields and absolute-work hints where no proof data is needed.
for p in groups.values():
 for path in p['chunks']:assert Path(path).is_file()
out=ROOT/'research_inputs'/(slug+'_witness.json.gz')
with gzip.GzipFile(str(out),'wb',mtime=0)as f:f.write(json.dumps(literal,separators=(',',':')).encode())
Path('work/5781_double_curve_literal_manifest.json').write_text(json.dumps({'witness':str(out.relative_to(ROOT)),'witness_bytes':out.stat().st_size,'chunk_count':sum(len(g['chunks'])for g in groups.values()),'chunks':[p for g in groups.values()for p in g['chunks']]},indent=2)+'\n');print('PACKED',out.stat().st_size,'bytes',sum(len(g['chunks'])for g in groups.values()),'archivedchunks')
