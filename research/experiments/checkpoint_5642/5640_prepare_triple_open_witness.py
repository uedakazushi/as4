from pathlib import Path
import json,gzip,io
p=json.load(open('work/5638_triple_tau_numerator_proposal.json'));r=json.load(open('work/5639_triple_tau_full_polynomial_membership.json'));assert r['status'].startswith('PASS_EXACT_QQ_TAU_ALL1365');NN=[]
for c in p['chunks']:
 j=json.load(gzip.open(c['path'],'rt'));assert j['start']==len(NN);NN.extend(j['numerators'])
assert len(NN)==1122
lit={'D_coefficients':p['D_coefficients'],'max_numerator_degree':p['max_numerator_degree'],'selected_source_columns':json.load(open('work/5615_triple_t3_exact_linear_annihilators.json'))['selected_source_columns'],'numerators':NN,'linear_forms':[[{'n':c['n'],'d':c['d']}for c in row]for row in json.load(open('work/5620_triple_tau_rational_reconstruction.json'))['linear_forms']],'cubic_coefficients':json.load(open('work/5630_triple_tau_conditional_cubic.json'))['coefficient_functions']}
path=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_triple_cubic_finite_open_exclusion_witness.json.gz')
with gzip.GzipFile(str(path),'wb',mtime=0)as f:
 with io.TextIOWrapper(f,encoding='utf-8')as g:json.dump(lit,g,separators=(',',':'))
print('PACKED_EXACT_TRIPLE_OPEN_WITNESS',path.stat().st_size)
