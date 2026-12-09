#!/usr/bin/env python3
"""Fixed all h=0 AS exclusion by actual J; global actual h phase unit."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_h_zero_E_ell_leading_phase_unit import compute as compute242,CERT as BASE242
from first_I_diagonal_qplus_h_zero_actual_J_reference_exclusion import ANCESTORS,actual_unit_chart_and_original_n_reference,actual_J_positive_reference_unit_cross
CERT='certificates/first_I_diagonal_qplus_entire_h_zero_all_AS_empty_actual_J_two_true_n_references_positive_unit_cross_global_general_qplus_h_AS_unit.json.gz'
HELPERS=['first_I_diagonal_qplus_h_zero_actual_J_reference_exclusion','verify_first_I_diagonal_qplus_h_zero_E_ell_leading_phase_unit','first_I_diagonal_qplus_h_zero_E_ell_leading_phase_unit','verify_first_I_diagonal_qplus_actual_J_h_covariance','first_I_diagonal_qplus_actual_J_h_covariance','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute242();assert previous==archive(BASE242),'fresh242 WHOLE differs from fixed global E ell-leading phase unit proof';chart=actual_unit_chart_and_original_n_reference(previous);cross=actual_J_positive_reference_unit_cross(chart);assert cross['all_closed_original_qplus_h_zero_AS_empty']and cross['actual_h_is_AS_unit_on_entire_original_general_qplus_AS_domain'];assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE242]+[p for p,k in ANCESTORS]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'GENERAL_QPLUS_ENTIRE_H_ZERO_ALL_ORIGINAL_AS_EMPTY_ACTUAL_J_TWO_TRUE_N_REFERENCE_POSITIVE_UNIT_CROSS_GLOBAL_GENERAL_QPLUS_ACTUAL_H_PHASE_AS_UNIT_COMPLETE','scope':'OriginalFirstI diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1/Aunit,actualkappa=i*k,f=k²+2k-1allconjugates. ENTIREh0ASempty,notmerelyonephaseboundary. Thereforeactualh=x0+alphaX+delta*bASunitonENTIREcurrentgeneralqplusASdomain. bunit230alsoholds,soh=1isavalidglobalASphasechartonthisscope. NOTentireqplusASempty/otherkappa/ASsufficiency/fullAS4.',
 'fresh242_whole_closed_E_ell_leading_V_zero_AS_empty_and_global_E_phase_unit_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_matched_actual_J_unit_q_z_chart_and_original_true_n_reference':chart,
 'fresh_actual_J_chart_invariance_two_original_n_references_positive_full_k2_unit_cross':cross,
 'entire_original_general_qplus_h_zero_AS_empty':True,
 'actual_h_is_AS_unit_on_entire_original_general_qplus_AS_domain':True,
 'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariables100/40000bit/100ktermsincludingallrowcomponents/2Mconstantcells. Genuineq,zphase/parentcoordinatesexplicitbothways; conservativeeverymonomial2ds+dr+6dq+2dz<=100anddr+2dq+2dz<=100. OriginaltrueAn*n+Bnreferences,nunchangedunderactualJ; noκstoragealiases. FULLactualk3originalreferencegraphmapsandk2crossbeforef. Allunitdenominatorsprovedκindependent; onlynumericκunitinverseexplicit(1-3k)/8inverse=-4(7+3k). NoNormofunknownphaseunit, solver, GF, CRT, reconstruction, ornewfixedweightinput. Failedglobalq/zGFfourvariablemodule120.074sretainednotextended; shortactualJidentitysupersedesit.',
 'remaining':'CurrentgeneralqplusASdomainhasglobalhunit; worknextonh=1originalall15QandmainP,bunit230. EntireqplusASexclusion/recognition/generalhphaseconstraints/otherintrinsicratios/normalizationboundaries/fullcoverage/ASsufficiency/Koszulity/isomorphisms/otherforms/fullAS4OPEN. H/E/ZunitsareNOTextendedoutsideformerh0justbecauseh0isempty. Old344necessarycommandsretainedwitholdfivebroadresourcefailuresdocumented; not345fullPASS.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_QPLUS_ENTIRE_H_ZERO_ALL_AS_EMPTY_ACTUAL_J_TWO_TRUE_N_REFERENCE_UNIT_CROSS_GLOBAL_H_AS_UNIT',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'entire h-zero actual J positive unit exclusion/global h unit fixed certificate mismatch'
