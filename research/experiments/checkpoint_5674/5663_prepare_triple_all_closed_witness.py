from pathlib import Path
import gzip,json,io,time
st=time.monotonic();proposal=json.load(open('work/5656_triple_tau_second_numerator_proposal.json'));proof=json.load(open('work/5657_triple_tau_second_full_polynomial_membership.json'));assert proof['status'].startswith('PASS_EXACT_QQ_TAU_ALL1365');NN=[]
for item in proposal['chunks']:
    chunk=json.load(gzip.open(item['path'],'rt'));assert chunk['start']==len(NN);NN.extend(chunk['numerators'])
assert len(NN)==1122
second={'D_coefficients':proposal['D_coefficients'],'expected_D_degree':101,'expected_max_numerator_degree':104,'selected_source_columns':json.load(open('work/5646_triple_tau_dual_selection.json'))['selected_source_columns'],'numerators':NN,'linear_forms':json.load(open('work/5620_triple_tau_rational_reconstruction.json'))['linear_forms']}
reg=json.load(open('work/5652_triple_tau_H_regular_basis.json'));reg['cubic_coefficients']=json.load(open('work/5653_triple_tau_H_cubic.json'))['coefficient_functions']
literal={'second_membership':second,'second_cubic_coefficients':json.load(open('work/5650_triple_tau_second_cubic.json'))['coefficient_functions'],'H_regular':reg,'rational_points':[json.load(gzip.open('work/5655_residual_point_witnesses/'+tag+'.json.gz','rt'))for tag in ['minus4','minus16over7']],'tau2_linear':json.load(gzip.open('work/5655_residual_point_witnesses/plus2.json.gz','rt')),'tau2_lifts':json.load(gzip.open('work/5662_tau2_seven_necessary_lifts.json.gz','rt'))}
path=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_triple_cubic_all_closed_AS_exclusion_witness.json.gz')
with gzip.GzipFile(str(path),'wb',mtime=0)as out:
    with io.TextIOWrapper(out,encoding='utf-8')as f:json.dump(literal,f,separators=(',',':'))
print('PACKED_TRIPLE_ALL_CLOSED_LITERAL',path.stat().st_size,'seconds',time.monotonic()-st,flush=True)
