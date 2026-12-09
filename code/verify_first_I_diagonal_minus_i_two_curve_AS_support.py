#!/usr/bin/env python3
"""Exact original -i parent AS support on two explicit parameter curves.

Fresh original15Q, positive P coefficients, all56 integer replays,
six rational closed-curve covers, and actual generator J. No finite
sample or multivariable gcd is used to infer a closed-value conclusion.
"""
import argparse,hashlib,json,resource,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_minus_i_marker_unsplit_fifteenQ import run as originalQ
from first_I_diagonal_minus_i_marker_fullQ_good_order_P import run as genericP
from first_I_diagonal_minus_i_marker_fullQ_P_integer_identity import run as genericReplay
from first_I_diagonal_minus_i_marker_Q_pole_rational_sources import run as source
from first_I_diagonal_minus_i_marker_curve_forward_P_triangle import run as triangle
from first_I_diagonal_minus_i_marker_curve_P_backsub import run as backsub
from first_I_diagonal_minus_i_marker_curve_P_integer_identity import run as replay
from first_I_diagonal_minus_i_marker_reciprocal_pole_cover import run as cover
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_minus_i_original_AS_support_on_two_explicit_parameter_curves.json.gz'
PRIOR='certificates/first_I_diagonal_minus_i_global_regular_marker_GL4_and_all_closed_six_phase_source_atlas.json.gz'


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));prior=archive(PRIOR)
 for p,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
 reports={};total=0
 for br in['linear','quadratic']:
  tensor=prior['fresh_two_global_marker_component_sources'][br]['actual_both_nil_tensor_frame'];(ROOT/f'work/first_I_diagonal_minus_i_parent_{br}_marker_tensor_frame.json').write_text(json.dumps(tensor,indent=2)+'\n');q=originalQ(br);w=genericP(br);r=genericReplay(br);reports[br]={'fresh_original15Q':q,'positive_P_weights_all56_replay':r};total+=q['native_products']+w['scalar_products']+r['integer_products']
 expected={'linear':{'n*u^2 - u^4 - u^2 - 1','n*u^4 + n - u^4 - 2*u^2 - 1','n^2*u^2 + n*u^4 - 2*n*u^2 + n - u^4 - 7*u^2 - 1'},'quadratic':{'h*u - 1','h*u + 1','h*u^2 - 1','h^2*u^2 - 1/2*h*u^4 - 1/2*h - 1/2*u^4 - 1/2','h^3*u^2 - 1','h^6*u^6 - 3*h^6*u^4 + h^5*u^6 + h^5*u^2 + h^4*u^6 + h^4*u^4 - h^3*u^6 - 3*h^3*u^4 + 3*h^3*u^2 + h^3 - h^2*u^2 - h^2 - h*u^4 - h + 3*u^2 - 1'}}
 units={'linear':{'n','n - 1','n + 1','n - 3','u','u - 1','u + 1','u^2 + 1'},'quadratic':{'h','h - 1','h + 1','h^2 + h + 1','h^2 + 1','u','u - 1','u + 1','u^2 + 1'}}
 for br,r in reports.items():
  fs={q for q,e in r['positive_P_weights_all56_replay']['actual_final_positive_weight_denominator_factors']};assert fs-units[br]==expected[br]
 curves={}
 for label in['linear_L','linear_A','quadratic_Mplus','quadratic_Mminus','quadratic_L','quadratic_N']:
  s=source(label);t=triangle(label);b=backsub(label);r=replay(label);total+=s['native_products']+t['scalar_products']+b['scalar_products']+r['integer_products'];curves[label]={'actual_curve_original_source':s,'positive_P_weights_all56_replay':r,'exact_forward_triangle_summary':{k:t[k]for k in['source_selected_coefficient_columns','selected_primitive_Q_times_variable_labels','small_pivot_variable_order','scalar_max_degree','scalar_products']},'exact_backsub_summary':{k:b[k]for k in['scalar_max_degree','scalar_products']}}
 c=cover();total+=c['native_products']+c['integer_products'];assert total<1000000
 pins=[PRIOR,'research/proofs/FIRST_I_DIAGONAL_MINUS_I_REGULAR_MARKER_SIX_PHASE_ATLAS.tex','code/first_I_diagonal_minus_i_marker_unsplit_fifteenQ.py','code/first_I_diagonal_minus_i_marker_fullQ_good_order_P.py','code/first_I_diagonal_minus_i_marker_fullQ_P_integer_identity.py','code/first_I_diagonal_minus_i_marker_Q_pole_rational_sources.py','code/first_I_diagonal_minus_i_marker_curve_forward_P_triangle.py','code/first_I_diagonal_minus_i_marker_curve_P_backsub.py','code/first_I_diagonal_minus_i_marker_curve_P_integer_identity.py','code/first_I_diagonal_minus_i_marker_reciprocal_pole_cover.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']
 out={'status':'ALL_CLOSED_ORIGINAL_MINUS_I_TARGET_AS_PARAMETER_SUPPORT_IS_CONTAINED_IN_TWO_EXPLICIT_CURVES','base':prior['base'],'fresh_generic_original_P_identities':reports,'fresh_six_rational_curve_positive_P_and_all56_replays':curves,'actual_J_and_positive_reciprocal_QQ_Bezout':c,'all_generic_nonunit_positive_coefficient_pole_factors_exactly_audited':True,'closed_curve_exclusion_logic':'For each curve the fresh identity is P=sum_j,l weight_jl*x_l*originalQ_j and every one of56cubic coefficients is independently replayed with integer clearing. At D(z)!=0,alloriginalASnecessaryQ implyP0. ActualgeneratorJ preservesU,scalarNakayama andPunit and maps(n,h,u)to(n,1/h,1/u),whichis z->1/z on eachrationalcurve. PositiveQQBezout sD+t*reciprocalD=g,withallgrootsexcludedbytheactualbase,ensuresD(z)andD(1/z)cannotbothvanish. Thus thereis nooriginaltargetAS atANYallowedclosedpointofthesesixcurves.','remaining_support_logic':'On h1, genericidentitypolesare L,A,K;closedL/AexclusionsleaveonlyK=(n-1)t2+(n-5)(n+1)=0. On quadraticmarker,closedhu+-1,hu2-1,h3u2-1exclusionsleaveFquartic orB6,6. B6,6 isJanti-reciprocal,andh2u4*F(1/h,1/u)-F(h,u)=(1-h2)(u2+1)^2isabaseunit. AnASpointwithB!=0wouldforcebothFandFreciprocalzero,acontradiction. OnlyB6,6=0remains.','residual_linear_curve':'K=(n-1)*t^2+(n-5)*(n+1)=0;h=1','residual_quadratic_curve':next(q for q in expected['quadratic']if q.startswith('h^6')),'limits':['No claim that either remaining curve contains AS points;their exact closed exclusions/admissions remainOPEN.','n0/n1,otherparentratios,originalsourceexhaustion,otherformsandcompleteAS4remainOPEN.','The finite guides only choose pivots;all claimed identities are exact characteristic-zero coefficient replays.'],'aggregate_native_scalar_integer_products':total,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};assert time.monotonic()-st<600;print('PASS entire closed -i AS parameter support reduced to two explicit curves','seconds',time.monotonic()-st,'products',total,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'two-curve closed AS support certificate mismatch'
