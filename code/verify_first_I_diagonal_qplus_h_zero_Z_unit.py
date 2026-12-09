#!/usr/bin/env python3
"""Fixed all-closed original h=0,Z=2X+b=0 AS exclusion and h=0 Z unit."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_actual_J_h_covariance import compute as compute237,CERT as BASE237
from first_I_diagonal_qplus_h_zero_Z_unit import BASE236,INPUT,closed_Z_zero_n_graph_source,closed_Z_zero_ell_graph_and_H_unit_source,closed_Z_zero_positive_H_contradiction
CERT='certificates/first_I_diagonal_qplus_h_zero_closed_Z_zero_original_AS_empty_two_actual_linear_unit_graphs_three_QQ_H_unit_weights_global_h_zero_Z_AS_unit.json.gz'
HELPERS=['first_I_diagonal_qplus_h_zero_Z_unit','verify_first_I_diagonal_qplus_actual_J_h_covariance','first_I_diagonal_qplus_actual_J_h_covariance','first_I_diagonal_qplus_h_zero_r_equals_s_and_monic_n','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute237();assert previous==archive(BASE237),'fresh237 WHOLE differs from fixed actual J/h0/n5 source';fixed=archive(INPUT);source=closed_Z_zero_n_graph_source(previous);ell=closed_Z_zero_ell_graph_and_H_unit_source(source,fixed);positive=closed_Z_zero_positive_H_contradiction(ell,fixed);assert positive['all_closed_original_h_zero_Z_zero_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE237,BASE236,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'QPLUS_ENTIRE_H_ZERO_CLOSED_Z_EQUALS_2X_PLUS_B_ZERO_ALL_ORIGINAL_AS_EMPTY_TWO_UNIT_LINEAR_GRAPHS_THREE_QQ_H_UNIT_POSITIVE_WEIGHTS_GLOBAL_H_ZERO_Z_AS_UNIT_COMPLETE','scope':'OriginalFirstI diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1/Aunit,actualkappa=i*k,f=k²+2k-1closedallconjugates. Wholeh0withprovedH/r-sASunits234/236andactualJcovariance237. AllclosedZ=2X+b=0ASempty=>ZASunitonh0ONLY. Noentireh0ASempty/generalhunit/ASsufficiency/fullAS4claim.','fresh237_whole_actual_J_h_covariance_and_reflected_n_five_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh_closed_Z_zero_original_all15_Q_actual_n_graph_and_all30_positive_Y_elimination':source,'fresh_closed_Z_zero_actual_ell_linear_unit_graph_three_scalar_and_H_unit_sources':ell,'fresh_full_QQ_three_positive_constant_weights_original_H_unit_contradiction':positive,'all_closed_original_h_zero_Z_zero_AS_empty':True,'Z_equals_2X_plus_b_is_AS_unit_on_entire_original_qplus_h_zero_AS_domain':True,'Z_AS_unit_NOT_claimed_outside_h_zero':True,'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/eachactualvariable100/physical2ds+dr+dl<=100anddr+dl<=100/40000bit/100ktermsincludingphaserowtotal/2Mconstantcells. Fullactualκk2beforef, noaliases. OnlyprovedASunitdenominators; numericκunitsuseconstantnorm. ActualHgraphTunitcomesfromHnotfromunknownNormT. Fixedliteralweightsonly,noGF/CRT/LLL/solver.','remaining':'Wholeh0ASsupport/exclusion/recognition stillOPEN; n5LCzero closedbranch/newZunitcomplement,h!=0/generalqplus/otherintrinsicratios/normalizationboundaries/fullcoverage/ASsufficiency/Koszulity/isomorphisms/otherforms/fullAS4OPEN. Allold339requiredcommandsretainedincludingdocumentedfiveoldbroadresourcefailures; not340fullPASS.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_QPLUS_H_ZERO_CLOSED_Z_ZERO_ALL_AS_EMPTY_TWO_UNIT_GRAPHS_THREE_QQ_H_UNIT_GLOBAL_Z_UNIT',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'h0/Z0 AS exclusion/whole h0 Z ASunit fixed certificate mismatch'
