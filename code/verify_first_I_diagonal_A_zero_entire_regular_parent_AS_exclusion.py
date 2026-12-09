#!/usr/bin/env python3
"""Fresh original sources, all-closed LC gate, entire regular-parent AS exclusion."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_global_unique_n_ratio import compute as compute226,CERT as BASE226,CU225
from first_I_diagonal_A_zero_entire_regular_parent_positive_P import INPUT,scaled_sources,closed_leading_gate,bivariate_sources,final_positive_P
CERT='certificates/first_I_diagonal_entire_regular_A0D1_original_parent_AS_empty_scaled_inverse_p_cubic_all_closed_LC_F2_F12_positive_one_three_bivariate_P_unit_weights.json.gz'
HELPERS=['first_I_diagonal_A_zero_entire_regular_parent_positive_P','first_I_diagonal_A_zero_V_zero_global_two_annihilators','verify_first_I_diagonal_A_zero_global_unique_n_ratio']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute226();assert previous==archive(BASE226),'fresh226 WHOLE originalQ/P/phase/globalunit/unique-n-ratio differs from frozen gold'
 assert archive(CU225)['entire_A_zero_parent_all_original_AS_candidates_are_proper']
 fixed=archive(INPUT);x=scaled_sources(previous,fixed);print('PASS_FRESH227_ALL18_SCALED_X_INITIAL_FRAMES',flush=True);closed=closed_leading_gate(x,fixed);print('PASS_FRESH227_ALL_CLOSED_F2_F12_LC_EXCLUSIONS',flush=True);biv=bivariate_sources(x,closed,fixed);final=final_positive_P(biv,closed,fixed);assert final['entire_proper_regular_A0D1_original_AS_empty']
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE226,CU225,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ENTIRE_REGULAR_A0D1_ORIGINAL_MAIN_P_UNIT_PARENT_ALL_CLOSED_AS_EMPTY_COMPLETE','scope':'First-I diagonal regular A0D1 original main-P-unit parent; n!=-1,0,3; regular u, r=u² and r(r²-1)!=0; kappa=i*k and k²!=1; all closed physical coefficients, both u roots and negative Nakayama sign. Full AS4 classification remains OPEN.',
 'fresh226_whole_original_source_and_unique_phase_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'fresh_all18_physical_scaled_inverse_p_initial_frames':x,'fresh_all_closed_low_x_linear_leading_zero_AS_exclusion':closed,'fresh_all_original_bivariate_Nec_P_and_essential_x3_scalar_frames':biv,'fresh_three_literal_QQ_positive_P_unit_weights':final,
 'entire_proper_regular_A0D1_original_parent_AS_empty':True,'entire_regular_A0D1_original_main_P_unit_parent_AS_empty':True,'entire_A_zero_finite_exception_AS_envelope_bound_both_u_per_sign':0,
 'logical_bridge':'Fresh226 WHOLE equals frozen certificate including fresh193/194 originalQ/P/phase. By225and179 allremainingASareproper. Actualphysicalx=S/p, fullforward/backpolynomialmaps preserveall18initialNec/P/referenceframes; qminus² is unitLC of genuine x3 core, unknownnorm not inverted. OwnNec2 lowLx=a*x+b. OnLCzero onlyknownunitcontentremoved givesE6=B4=0. Two literalQQ Sylvesterweights imply knownunit*F2³*F12=0. ALLF2roots force s-1=0 contradictregularity; ALLF12roots monicfinitealgebra rank36 and singleNec12positiveONE identity. Onlythen a,b units/xunique. FullallNec/P andESSENTIALQx3homogeneousimages intoQQ[s,k]; Psmallpositivebridge andNONZERONUMERIC S3+S7=-6R necessity. ThreefixedQQweights yield provedunitM*Tsmall contradiction. Properempty plus retainedCu225/C0179empty implies entire SAMEregularparentempty, allclosed/bothuroots/negativeNak. No globalAS4completion.',
 'verification_scope':'Fresh226 WHOLE independently compared, then allnewmaps/Sylvesteridentities/allclosedfieldinverses/Nec12positiveONE/allscalarhomogeneousbridges/finalthreeQQweights nativeexact. Prior225and179 adoptedtheorems retained via226 pins, not separately-wholererun. NoWIPfiles/discoverydata/modularranks/finitepoints used asproofinputs.',
 'resource_controls':'Eachmeaningfulstage120s/whole600s/2GiB/1mproducts/actualvariabledegrees100/40000bits/100kterms/2mconstantcells. Physicalscaledx=S/p usesALLfullbackmaps and4dx+dk<=100; actualkappa neverrenamed/chunked. ClosedF2/F12 are actualclosedcoefficientquotientalgebras withnativeQQinverseandpositiveidentityreplay.',
 'remaining':'SAMEregularA0D1 parent nowempty. Otherparents, exceptional n or u, originalP-zero/xy-zero/t²=4/triple-root boundaries, non-scalar/resonant semisimple bases, ASsufficiency/fullisomorphisms/coverage/unipotentglue remain perCOVERAGE. ProjectACTIVE/OPEN.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_ENTIRE_REGULAR_A0D1_ALL_CLOSED_ORIGINAL_AS_EMPTY',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'entire regular A0D1 AS-exclusion fixed certificate mismatch'
