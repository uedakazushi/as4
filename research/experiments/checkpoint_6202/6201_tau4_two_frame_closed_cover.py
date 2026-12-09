from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly
st=time.monotonic();first=json.load(open('work/6194_tau4_univariate_empty_chart.json'));second=json.load(open('work/6200_tau4_common_empty_chart.json'));p=lambda a:fmpq_poly(list(map(fmpq,a)));H1=p(first['excluded_denominator_radical']);H2=p(second['excluded_denominator_radical']);common=H1.gcd(H2);k=fmpq_poly([0,1]);allowed=k*(k*k-1)*(k+2)*(2*k+1);q,r=divmod(allowed,common);assert not r,('UNCOVERED_DENOMINATOR_ROOTS',common.factor())
assert first['original_P_pullback_identically_zero']and second['original_P_pullback_identically_zero'];assert len(first['necessary_linear_coefficients'])==len(second['necessary_linear_coefficients'])==8
axes=[]
for prefix in ['6196_xzero_tau4','6197_yzero_tau4']:
 model=json.load(open('work/'+prefix+'_empty_chart.json'));meta=json.load(open('work/'+prefix+'_matrix.json'));positive=json.load(open('work/'+prefix+'_positive.json'));negative=json.load(open('work/'+prefix+'_negative_control.json'))
 assert model['status']=='PASS_FIXED_TAU4_AXIS_NECESSARY_LINEARS_FORCE_P_ZERO_EMPTY_ORIGINAL_CHART'and model['P']=='0'
 assert (positive['source_functions_per_target'],positive['targets'],positive['all_rows_checked'])==(1082,8,1360)
 assert len(model['necessary_linear_forms'])==8 and len(model['free_original_coordinate_indices'])==4
 assert negative['status']=='PASS_ACTUAL_AXIS_UNSELECTED_TARGET_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_INTEGER_LITERAL'
 axes.append({'k':model['k'],'tau':model['tau'],'full4kernel_Pzero':True,'eight_all1360_integer_row_identities':True,'same_proposal_actual_negative_rejected':True})
out={'status':'PASS_TWO_UNIVARIATE_FRAMES_PLUS_BOTH_AXES_COVER_ENTIRE_TAU4_CURVE_EXCEPT_OLD_TRIPLE_AND_MINUSONE_FIBRES','first_H_degree':H1.degree(),'second_H_degree':H2.degree(),'gcd_H1_H2':list(map(str,common.coeffs())),'gcd_factors':[{'coefficients':list(map(str,f.coeffs())),'multiplicity':int(e)}for f,e in common.factor()[1]],'gcd_divides_k_kminus1_kplus1_kplus2_2kplus1':True,'axes':axes,'remaining_k1_and_minus1_NONAS_by_old_complete_parents':True,'all_other_k_except0_empty_original_Punit_rank6_chart':True,'scope':'Allchar0closedκunit: at leastonewhole8identityframe has allDs/K invertible outsidegcdH; BOTH fullkernels forcePzero. Axes separatelynative, k±1parentNONAS. Finitefactorrootcontrolsdidnotserveasproof. Nootherchartcoverage/fullAS4.','seconds':time.monotonic()-st}
Path('work/6201_tau4_two_frame_closed_cover.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
