#!/usr/bin/env python3
"""Fixed actual J h-one difference and H-zero closed phase exclusion."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_h_zero_actual_J_reference_exclusion import compute as compute243,CERT as BASE243
from first_I_diagonal_qplus_h_one_closed_H_phase_unit import INPUT,BASE242,BASE241,BASE240,BASE237,BASE234,matched_sources,original_h_one_quadratics_and_actual_J_reference,closed_H_b_equals_s_plus_one_original_two_phase,twelve_QQ_positive_constant_unit
CERT='certificates/first_I_diagonal_qplus_h_one_closed_H_b_equals_s_plus_one_all_AS_empty_actual_J_original_n_graph_twelve_QQ_unit_global_closed_H_phase_unit.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit','first_I_diagonal_qplus_h_one_closed_H_phase_unit','verify_first_I_diagonal_qplus_h_zero_actual_J_reference_exclusion','first_I_diagonal_qplus_h_zero_actual_J_reference_exclusion','first_I_diagonal_qplus_h_zero_n_leading_unit','first_I_diagonal_qplus_actual_J_h_covariance','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute243();assert previous==archive(BASE243),'fresh243 WHOLE differs from fixed global h unit proof'
 original,J,chain=matched_sources(previous);general=original_h_one_quadratics_and_actual_J_reference(original,J);closed=closed_H_b_equals_s_plus_one_original_two_phase(general);unit=twelve_QQ_positive_constant_unit(closed,archive(INPUT))
 assert unit['all_original_general_qplus_H_zero_and_b_equals_s_plus_one_h_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE243,BASE242,BASE241,BASE240,BASE237,BASE234,INPUT]+['code/'+name+'.py'for name in HELPERS]
 out={'status':'GENERAL_QPLUS_H_ONE_ACTUAL_J_TWO_Y_REFERENCE_DIFFERENCE_CLOSED_PARENT_H_ZERO_B_EQUALS_S_PLUS_ONE_ALL_ORIGINAL_AS_EMPTY_TWELVE_QQ_POSITIVE_UNIT_AND_CLOSED_H_PHASE_UNIT_COMPLETE',
 'scope':'Original First I diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates. Global hunit243 permits h=1. General actual J quadratic reference difference proved. On closed parent H=(s-r)(s-r²)+sr*ell=0, exclude b=s+1 and prove L=(s+1)-b ASunit, homogeneous(s+1)h-beta. Not all H0ASempty/not general qplusASempty/not ASsufficiency/fullAS4.',
 'fresh243_whole_entire_h_zero_AS_empty_global_h_phase_unit_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_matched_243_to_original_general_source_and_actual_J_hash_chain':chain,
 'fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference':general,
 'fresh_closed_H_b_equals_s_plus_one_original_n_graph_and_twelve_two_phase_positive_necessities':closed,
 'fresh_full_k2_twelve_literal_QQ_positive_constant_unit_identity':unit,
 'all_closed_original_general_qplus_H_zero_and_b_equals_s_plus_one_h_AS_empty':True,
 's_plus_one_h_minus_beta_is_AS_unit_on_entire_closed_H_zero_general_qplus_original_AS_domain':True,
 'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariabledegree100/40000bit/100ktermsincludingfullphaseandreferencecoefficientrows/2Mconstantcells. Physicaleachactualmonomial2ds+dr+dell<=100anddr+dell<=100. Actualknotstoragealiases; fullk²positiveQQidentitiesbeforef. Original h1all15 generated from freshmatched243->234 positiveoriginalframe; actual237full48transport/16inverse coefficients matched. Onlyknownκ-independentASunitdenominators, ornumericκunitinverse. NoNormofunknownASunit, solver/GF/CRT/RRinthefixedverifier. DirectQQtwo-phase120.031sfailedretained; separate65QQminoridentity91.030s/native47.560s/12678bitisdiscoveryonly. Compactpureactuals4/QQ[r]coefficientcomparison56x120/rank54/184464cells/inputr26/canonicalr17,153primes4590bits/994coefficients20.347s,fulltwoQQ24products2212bit. Fixedinput12literalQQweightsonly.',
 'remaining':'EntireparentH0ASexclusion/recognitionandgeneralqplusASexclusion/recognitionOPEN. NextuseLunitandactualJreference,whoseXcoefficientis-(k-1)(s+1-b)E,whereonH0E=(s-r)N1/sunit; obtaintrueXgraphandglobalYgraph,thenoriginal15necessitiesinonephase. Genuineinvariantphase t=b/(s+1-b),t+1unit, canmaketheZ=2X+bgraphaffineint. GeneralHunitNOTassumed; oldh0-onlyunitsnotusedonh1. Otherintrinsicratios/fullcoverage/ASsufficiency/Koszulity/isomorphisms/otherforms/fullAS4OPEN. All345priorvalidationcommandsretainedandthisoneadded,not346fullPASS;oldfivebroadresourcefailuresremain.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_GENERAL_QPLUS_H_ONE_CLOSED_H_B_EQUALS_S_PLUS_ONE_AS_EMPTY_ACTUAL_J_TWELVE_QQ_UNIT_CLOSED_H_PHASE_UNIT',time.monotonic()-st,flush=True)
 return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'closed H h-one phase unit fixed certificate mismatch'
