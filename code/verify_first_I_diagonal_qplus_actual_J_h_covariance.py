#!/usr/bin/env python3
"""Fixed actual J covariance and reflected degree-five n necessity on h=0."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_h_zero_r_equals_s_and_monic_n import compute as compute236,CERT as BASE236
from first_I_diagonal_qplus_actual_J_h_covariance import INPUT,BASE230,BASE228,matched_ancestral_sources,original_J_phase_covariance,physical_parent_J_and_reflected_monic
CERT='certificates/first_I_diagonal_qplus_actual_J_all48_original_phase_maps_unit_h_b_scales_h_zero_involution_and_reflected_n_degree_five_necessity.json.gz'
HELPERS=['first_I_diagonal_qplus_actual_J_h_covariance','verify_first_I_diagonal_qplus_h_zero_r_equals_s_and_monic_n','first_I_diagonal_qplus_h_zero_r_equals_s_and_monic_n','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']


def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute236();assert previous==archive(BASE236),'fresh236 WHOLE differs from fixed monic n6/fibre12 source';old230,old228,chain=matched_ancestral_sources(previous);phase=original_J_phase_covariance(old230,old228,archive(INPUT));reflected=physical_parent_J_and_reflected_monic(previous);assert phase['h_zero_entire_original_AS_domain_is_preserved_by_actual_J']and reflected['actual_n_degree_five_necessary_relation_from_original_J'];assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE236,BASE230,BASE228,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'QPLUS_ACTUAL_J_ALL48_ORIGINAL_RAW_PHASE_COVARIANCE_UNIT_TRIANGULAR_INVOLUTION_H_B_SCALES_H_ZERO_Z_ACTION_REFLECTED_N_DEGREE_FIVE_NECESSITY_COMPLETE','scope':'FirstI diagonal originalmainPunitAS n!=-1,0,1,3 regularu, D1/Aunit, actualf=k²+2k-1closedincludingallconjugates. Entiregeneralqplus h transformsbyprovedunit, henceh0preserved; actualJtransport/Zactionandreflectednnecessity. NOTallh0ASempty/notfullAS4.', 'fresh236_whole_monic_n_six_and_total_fibre_twelve_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh_matched_236_to_228_ancestral_original_source_hash_chain':chain,'fresh_all_original_raw_phase_J_backmaps_triangular_unit_involution_h_b_Z_covariance':phase,'fresh_physical_parent_J_units_and_actual_reflected_monic_n_difference':reflected,'actual_J_preserves_h_zero_entire_original_AS_domain':True,'actual_original_n_satisfies_reflected_degree_five_relation_on_h_zero':True,'global_n_degree_five_leading_coefficient_AS_unit_NOT_claimed':True,'Z_phase_AS_unit_NOT_claimed':True,'full_qplus_h_zero_AS_exclusion_NOT_claimed':True,'resource_controls':'Eachmeaningfulstage120s/whole600s/2GiB/1mproducts/eachactualvariable100/40000bit/100ktermsincludingphasecoefficientrowtotal/2Mconstantcells. Originalrawparametercontext(n,u,A,C,k)usesactualindependentu/A/Cdegrees. Descendedcontext(n,s,r,l,k)alsoenforces2ds+dr+dl<=100anddr+dl<=100oneveryactualmonomial. Trueκfullnativekproductsbeforef; noaliases/unknownminororNorminverses. FixedliteralTonly; nofieldsolver/GF/CRT/LLL.','remaining':'Entireh0ASsupport/exclusion/recognition,h!=0/generalqplus/otherintrinsicratios/normalizationboundaries/fullcoverage/ASsufficiency/Koszulity/isomorphisms/otherforms/fullAS4OPEN. Newdegree5relationleadingcoefficientNOTASunit; openfibrelength10onlythere, globalold12retained. Old338validationsretainedwithfiveoldbroadresourcefailuresdocumented; not339fullPASS.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_QPLUS_ACTUAL_J_ALL48_UNIT_H_B_H_ZERO_Z_AND_REFLECTED_N_FIVE',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))


if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'actual J covariance/reflected n5 fixed certificate mismatch'
