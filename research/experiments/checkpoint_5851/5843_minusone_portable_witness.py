from pathlib import Path
import json,gzip,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_minusone_all_closed_AS_exclusion'
def rd(p):return json.load(gzip.open(p,'rt')if str(p).endswith('.gz')else open(p))
lit={'chunk_sets':{}}
for kind,group in [('minusone','large'),('mkernel','kernel'),('msmall','small')]:
 meta=rd('work/5743_'+kind+'_numerator_proposal.json');chunks=[]
 for rec in meta['chunks']:
  p=Path(rec['path']);dest=Path('research/experiments/checkpoint_'+('5844'if kind=='msmall'else'5836'))/'literal_witness_chunks'/p.parent.name/p.name
  if not dest.exists():dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
  assert dest.read_bytes()==p.read_bytes();chunks.append(str(dest))
 lit['chunk_sets'][group]={'D_coefficients':meta['D_coefficients'],'max_numerator_degree':meta['max_numerator_degree'],'chunks':chunks}
lit.update(five_initial_rows=rd('work/5799_minusone_five_linear_RR.json')['linear_forms'],regular5L=rd('work/5808_minusone_regular_five_rows.json'),flat_plane=rd('work/5801_minusone_simple_plane_flat_limit.json'),simple_plane=rd('work/5828_minusone_canonical_plane.json'),original_source_columns=rd('work/5796_minusone_tau9_linear_witness.json.gz')['selected_source_columns'],first_closed_ranks=rd('work/5822_minusone_first_closed_positive_ranks.json'),small_selection=rd('work/5828_minusone_local_second_selection.json'),second_closed_exception_set=rd('work/5840_minusone_second_membership_and_exceptions.json'),second_closed_ranks=rd('work/5841_minusone_second_closed_positive_rank.json'),limit_conics=rd('work/5804_minusone_limit_auxiliary_conics.json'),plane_aux_membership=rd('work/5805_minusone_plane_P_aux_membership.json'),tau2={'first_linear':rd('work/5818_minusone_tau2_original_three_linear_witness.json.gz'),'Psquare_witness':'research/experiments/checkpoint_5836/5825_minusone_tau2_Psquare_linear_witness.json.gz','RUR':rd('work/5831_minusone_tau2_six_candidate_RUR.json')})
p=Path('research_inputs/'+slug+'_witness.json.gz')
with gzip.GzipFile(str(p),'wb',mtime=0)as f:f.write(json.dumps(lit,separators=(',',':')).encode())
print('WITNESS',p.stat().st_size)
