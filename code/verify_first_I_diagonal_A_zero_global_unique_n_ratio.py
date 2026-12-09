#!/usr/bin/env python3
"""Global A0 unique intrinsic n/c ratio, full scalar sources and exception5610."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_M_zero_all_closed_and_phase_unique import compute as compute193,CERT as BASE193
from verify_first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge import compute as compute194,CERT as BASE194
from first_I_diagonal_A_zero_global_unique_n_ratio import INPUT,physical_sources,global_parameter_unit,unique_phase,all_parameter_scalar_frames

BASE206='certificates/first_I_diagonal_A_zero_open_M_adic_quadratic_patches_finite_leading_16830_exception_43770_all_closed.json.gz'
QP208='certificates/first_I_diagonal_A_zero_qplus_zero_entire_all_C_original_AS_exclusion_all_closed_positive_P_and_V_zero_eta_global_unit.json.gz'
V212='certificates/first_I_diagonal_A_zero_entire_V_zero_all_closed_two_positive_P_annihilators_global_V_unit.json.gz'
FREE220='certificates/first_I_diagonal_A_zero_global_proper_Delta_unit_actual_kappa_graph_base_hypersurface_free_rank3_all90_Q_all16_Nec_P_true_n_action.json.gz'
DELTA221='certificates/first_I_diagonal_C_equals_u_graph_Delta_zero_all_closed_original_AS_empty_four_bounded_low_rows_two_k72_scalar_minors_global_all_C_Delta_unit.json.gz'
Z224='certificates/first_I_diagonal_A_zero_entire_Z_zero_physical_y_low_linear_k2plus3_closed_two_positive_weights_three_scalar_P_unit_global_Z_unit_exception32310.json.gz'
CU225='certificates/first_I_diagonal_C_equals_u_entire_all_closed_original_AS_empty_low_n_linear_LC_unit_two_parameter_three_scalar_positive_P_global_C_minus_u_unit_exception16830.json.gz'
CERT='certificates/first_I_diagonal_A_zero_global_parameter_A_B_kappa2plus3_units_universal_unique_n_over_c_two_QQ_closed_weights_all_original_scalar_frames_fixed_r_kappa6_exception5610.json.gz'
HELPERS=['first_I_diagonal_A_zero_global_unique_n_ratio','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame','verify_first_I_diagonal_A_zero_M_zero_all_closed_and_phase_unique','verify_first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge']

def compute():
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p193=compute193();assert p193==archive(BASE193),'fresh193 WHOLE original15Q/threephase/M0/uniquephase mismatch';previous=compute194();assert previous==archive(BASE194),'fresh194 WHOLE actualP/parameterbridge/t-qminus/all16Nec mismatch';assert previous['fresh_M_unit_unique_phase_and_parameter_necessities']==p193['fresh_M_unit_unique_phase_and_parameter_necessities']
    retained=[BASE206,QP208,V212,FREE220,DELTA221,Z224,CU225]
    for path in retained:
        for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    assert archive(V212)['entire_A_zero_parent_V_is_AS_unit'];assert archive(Z224)['entire_A_zero_parent_VZ_is_AS_unit'];assert archive(CU225)['entire_A_zero_parent_all_original_AS_candidates_are_proper']
    fixed=archive(INPUT);S=physical_sources(previous,archive(BASE206),fixed);G=global_parameter_unit(S,fixed);L=unique_phase(S,G,fixed);P=all_parameter_scalar_frames(S,L,fixed);assert G['S_is_AS_unit_on_entire_proper']and L['all_closed_proper_h_and_n_unique_per_r_c_kappa']
    old=archive(BASE206)['fresh_all_closed_finite_common_leading_boundary_and_entire_exception_bound'];assert old['all_closed_bad_leading_parameter_s_k_pair_bound']==2805 and old['actual_unique_p_image_ON_ALL_LC_ZERO'];bound=2805*2;assert bound==5610
    assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE193,BASE194]+retained+[INPUT]+['code/'+h+'.py'for h in HELPERS]
    out={'status':'GLOBAL_A_ZERO_PARAMETER_A_B_KAPPA2PLUS3_AS_UNITS_UNIQUE_N_OVER_C_ALL_ORIGINAL_SCALAR_FRAMES_FIXED_R_KAPPA6_FINITE_EXCEPTION5610_COMPLETE',
        'scope':'FirstI diagonal regularA0D1 originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k²!=1,ALLclosedphysicalcoefficients/bothuroots/negativeNak. By225allremainingASproperand224VZunit. Universaln/cformulaandASunitgatesonthisparent, notfullproperASrecognition/exclusion/globalAS4completion.',
        'fresh193_whole_original_Q_M_zero_exclusion_and_unique_phase_sha256':hashlib.sha256(json.dumps(p193,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh194_whole_original_P_all16_Nec_and_t_qminus_exclusions_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        'fresh_all17_original_Nec_P_two_way_physical_Hps_maps_and_low_Q2':S,'fresh_two_fixed_QQ_closed_S_zero_exclusion_and_Q2_h0_unit':G,'fresh_essential_reference_H3_inverse_phase_linear_and_universal_n_ratio':L,'fresh_all_original_parameter_scalar_Nec_P_frames_and_uniform_fibers':P,
        'entire_A_zero_parent_intrinsic_A_r_B_r_kappa2plus3_are_AS_units':True,'entire_A_zero_parent_n_over_c_unique_rational_function_of_r_kappa':True,'entire_A_zero_parent_actual_remaining_phase_free_rank_over_parameter_unit_base':1,
        'fixed_r_c_kappa_normalized_AS_candidate_bound_both_u_per_sign':2,'fixed_r_kappa_normalized_AS_candidate_bound_both_u_per_sign':6,'fixed_r_c_t_V_normalized_AS_candidate_bound_both_u_per_sign':2,'fixed_r_c_V_normalized_AS_candidate_bound_both_u_per_sign':12,
        'all_closed_bad_leading_normalized_AS_candidate_bound_both_u_per_sign':bound,'entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_sign':bound,
        'logical_bridge':'Fresh193WHOLE andfresh194WHOLE equaloldgolds andtheiractual16Necmatch. Fulloriginaln,r,c,ktoh=M/p,p=rc,s=1/r independentHorner/clearingmaps keepall16Nec/actualP/extra0. Actualsource4knownunitratioverifiesoldreferenceH3. GlobalV212/Z224givereferenceleadingandh0unit. Ownsources14-minus13afterpositiveleadingh3giveQ2h2p3s4k15. TwofixedQQ[h,p,s,k]weights WNQ2+WSS=p³s(s-1)V_sh² knownunit=>S=2sk(k³+2k+1)-(k-1)(k²+3)ASunitALLproper. THENQ2h0knownunit. Actualphysicalw=1/h=p/M inversecoefficientmaps; essentialoldH3w³imagereplayedbymonicinverseQ2givesLw=aw*w+S,aw=2k(k-1)(k²+3)(s-1)K_s. w/Sunit=>awunit=>k²+3ASunit. ThusLh=S*h+awnecessarywithunitLC; actualr,c,nclearedgraphgivesA_r*n+c*B_r=0,A_r=r(k-1)(k²+3)-2k(k³+2k+1),B_r=r²(k-1)(k²+3)+r(-4k4+2k3-6k²-2k-6)-2k4-8k²+2k. A_r=-rSunitandn/cunit=>B_runit; n/c=-B_r/A_r unique. NoCuLtransfer:properoriginalproofderivedhere,225allASproperextendsglobalparent. AllactualNec/PandoldH3scalarimagesunderFULLhomogeneoushsubstitution/knownparameterunitfactorization. Monichlinearfree1overparameterunitbase. Actualrefscalarp3withp0=qminus²S³unit=>fixeds,k<=3p,eachuniquephysicalc/r/n/phaseand2u=>fixedr,k<=6/sign. Fixedr,c,k<=2/sign; retained220Deltaunitgraphuniqueκfixedr,c,t,V=>2; degree6actualVpolynomial=>fixedr,c,V<=12. Retained206badleading2805(s,k)pairsanduniqueponbadleading,nowuniqueninsteadof3=>5610not16830. NoASsufficiency/fullAScount/globalproperempty.',
        'retained_verification_scope':'Fresh193WHOLE includesactualQdescent/Mzero/phase;fresh194WHOLE includesactualoriginalPbridge/all16Nec/closedt-qminus. Allnewphysicalmaps/leadingandh0positivequotients/lowQ2/twoQQclosedweights/physicalinversewessentialH3linear/fulloriginaluniversalgraph/allparameterunitimages/allNecPscalarframescomputednative. Old206/208/212/220/221/224/225adoptedtheorems/allpinnedhashesretained,notwholereruns. Discovery3varmod1009P*B0membershipNOTQQASexclusion; modularlift120STOP NOTproof. Nocharacteristicpsamplingintheacceptedargument.',
        'resource_controls':'Eachmeaningfulstage120s/whole600s/2GiB/native1mproducts/eachactualvariable100/40000bits/100kterms/2mcoefficientcells. Genuineh=M/pandw=p/Mphysicalinversegraphs,n/r/c/kretainedinforwardbackmaps; EVERYsourcepolynomial2dh+dk<=100 anddp+ds<=100, inversewstage2dw+dk<=100. Noκrename/chunking/unknownnorminverse. ClosedSprototype45products/maxh2p3s7k32/26bits; originalfullinverseframe551productsmaxw3p14s12k41/originalκweight45/38bits; scalarprototype353productsmaxh3p8s11k36/34bits.',
        'remaining':'GlobalA_r/B_r/k²+3units/uniqueactualn/cratio/alloriginalparameterNecPframes/fixedfibers2,6,12/finiteexception5610 COMPLETE. Remainingpropercurve/finitebadleading5610/L09360/actualASrecognition/exclusion/sufficiency/isomorphisms/otherparents/forms/unipotentglue/globalAS4OPEN.',
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
    print('PASS_GLOBAL_A_ZERO_A_B_KAPPA2PLUS3_UNITS_UNIQUE_N_OVER_C_ALL_SCALARS_FIXED_R_KAPPA6_EXCEPTION5610',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'globalA0parameterunits/uniqueactualnratio fixedcertificate mismatch'
