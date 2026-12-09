#!/usr/bin/env python3
"""Fixed all-closed H-zero necessary phase fibre length <=5."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit import compute as compute245,CERT as BASE245
from first_I_diagonal_qplus_closed_H_phase_fibre_five import positive_quintic_rows,leading_unit_and_fibre_bound
CERT='certificates/first_I_diagonal_qplus_closed_H_zero_all_original_fifteen_positive_quintics_leading_unit_ideal_fixed_parent_necessary_phase_fibre_length_five.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_phase_fibre_five','first_I_diagonal_qplus_closed_H_phase_fibre_five','verify_first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit','first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute245();assert previous==archive(BASE245),'fresh245 WHOLE differs from fixed second closed-H phase unit'
 rows=positive_quintic_rows(previous);bound=leading_unit_and_fibre_bound(rows,previous)
 assert bound['all_closed_H_zero_fixed_s_r_n_k_original_necessary_phase_scheme_length_at_most_five'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE245]+['code/'+name+'.py'for name in HELPERS]
 out={'status':'GENERAL_QPLUS_CLOSED_PARENT_H_ZERO_ALL_ORIGINAL15_POSITIVE_W_QUINTICS_UNIT_LEADING_IDEAL_ALL_CLOSED_FIXED_PARENT_NECESSARY_PHASE_SCHEME_LENGTH_FIVE_COMPLETE',
 'scope':'Original First I diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates,hunit243/h1; closedPARENTH0,Lunit244,t+2unit245. Genuinew=b/(2(s+1)-b),w/w±1unit. EVERYclosedfixed(s,r,n,k)withprovedparentASunitgates: normalizedoriginalnecessaryphaseSCHEME(original15QPLUSactualJreference,provedphaseunitopens)length<=5includingnilpotents,notjustnumberofpoints. Not all H0ASempty/not ASsufficiency/notrelativeflatness/notglobalfinitenessoflocalizedphasechart/fullAS4.',
 'fresh245_whole_closed_true_t_minus_two_AS_empty_global_second_H_zero_phase_unit_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_genuine_w_phase_graphs_original15_positive_quintics_and_all14_leading_maps':rows,
 'fresh_positive_leading_unit_ideal_and_all_closed_fixed_parent_scheme_length_five':bound,
 'all_closed_fixed_s_r_n_k_H_zero_necessary_phase_scheme_length_at_most_five':True,
 'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariables100/40000bit/100ktermsINCLUDINGall15quinticcoefficientrowsANDall14fullk²leadingreferenceproducts/2Mconstantcells. Originalparentphysical2ds+dr+dell<=100anddr+dell<=100; actualgenuinephasewindices<=100areexplicitcoefficientarrays,notκstoragealiases. Full15quinticparentfractionrowsnativeexpandedandall14LCbackmapsverified. Noadditionalweightinput/solver/GF/CRT/RR/unknownNorm. Theonlyneededunitidentityisleadingideal: noindividualLCunitassumed. Explicitfullweightedquinticall-lower-coefficientreferenceexpansionhit100kandstopped; preservedfailure,noextension/chunking. Changedmathematicalclaim/proof to bounded15quinticsplusboundedLCideal and elementaryfixed-fieldfinite-dimensionlemma; unneededexpandedweightedquinticNOTclaimed.',
 'remaining':'EntireH0ASexclusion/recognition/generalqplusASexclusion/recognitionOPEN. Fixedparentnecessaryphasefiberuniformlength<=5nowproved,notexistenceofAScandidate/sufficiency/reducedness/flatness/globalfinitechart. Nextuseexplicit15quinticrowsforlow-degreepositivephasecombinationsoractualparentrankminors,tofindparentASsupport/equivalence/remainingH0exclusion; keepunitLCidealnotindividualunknownLCinverse. Otherintrinsicratios/fullcoverage/Koszulity/isomorphisms/otherforms/fullAS4OPEN. All347priorvalidationcommandsretainedandthisadded,not348fullPASS;oldfivebroadresourcefailuresremain.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_GENERAL_QPLUS_CLOSED_H_ORIGINAL15_QUINTICS_LEADING_UNIT_ALL_CLOSED_NECESSARY_PHASE_FIBRE_LENGTH_FIVE',time.monotonic()-st,flush=True)
 return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'closed H necessary phase fibre length five fixed certificate mismatch'
