#!/usr/bin/env python3
"""Close all n1 intrinsic ratios and the old opposite-ratio n1 hole."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_intrinsic_parent_ratio_atlas import compute as atlas
from first_I_diagonal_n1_t2_two_exact_intrinsic_ratios import run as special
ATLAS='certificates/first_I_diagonal_intrinsic_parent_ratio_geometric_atlas.json.gz'
N1='certificates/first_I_xy_one_all_closed_original_exhaustion.json.gz'
T2='certificates/first_I_simple_tau2_arithmetic_AS.json.gz'
T2FINITE='certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz'
PLUS='certificates/first_I_diagonal_linear_parent_global_original_AS_constructed_h1_K4_all_closed.json.gz'
OPPOSITE='certificates/first_I_diagonal_minus_i_parent_ratio_entire_closed_original_target_AS_exclusion.json.gz'
CERT='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
def compute():
 st=time.monotonic()
 for path in (ATLAS,N1,T2,T2FINITE,PLUS,OPPOSITE):
  prior=archive(path)
  for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 a=atlas();assert a==archive(ATLAS);r=special();assert r['all256_original_right_cyclic_coefficients_exact']and r['original_symmetric6_block_rank']==6;assert all(v['rank_Bv']==2 and v['rank_symmetric_product_derivative']==3 and v['all32_parent_kernel_coefficients_exact']and v['unique_intrinsic_ratio_equals_i']for v in r['both_nil_parent_records']);assert archive(N1)['all_original_Punit_AS_candidates_exhausted']and archive(N1)['allowed_unprocessed_parameter_count']==0;assert archive(T2)['all_six_candidates_AS_by_field_embeddings_and_actual_reflection']
 pins=[ATLAS,N1,T2,T2FINITE,PLUS,OPPOSITE,'research_inputs/first_I_simple_tau2_arithmetic_Koszul_seed_discovery.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','code/first_I_diagonal_n1_t2_two_exact_intrinsic_ratios.py'];out={'status':'N1_ALL_ORIGINAL_AS_INTRINSIC_RATIOS_EQUAL_NAKAYAMA_SIGN_AND_OPPOSITE_RATIO_EXCLUDED_AT_ALL_N_NOT_MINUS1_ZERO3','fresh_original_intrinsic_parent_ratio_atlas':a,'fresh_n1_t2_two_exact_parent_ratios':r,'scope':'n1,regularu:t=u+u^-1,t(t2-4)nonzero,originalmainPunitAS,NOintrinsicratioassumption. Bothnilratiosare+i forscalarNakayama+i,and-i forscalarNakayama-i. Gluingretained147excludesoppositekappa=-i forNakayama+i atALLclosedn!=-1,0,3,regularu;conjugatestatementfornegativeNakayama. n0classification124retainedseparately.','logical_bridge':'For n1,t2!=2,retainedfulloriginalexhaustionN1 (noratioassumption) givesconstructedh1/hi/h-iPunitpoints. Literalconstructedplaneincidence172/171holdswithkappa+i forBOTHphysicaluroots;uniqueintrinsicratioatlasforcesboth+i,independentlyofinitialratio. At t2=2,retainedfinitecandidateclassification/arithmeticAS gives3ASrepresentativesandactualJimages(sixpoints). FreshliteralchangedoriginaltensoroverQQ(q,i),q3-282q2+811q-257939=0,hasrank6symmetricblockandall256cyclicidentities. Fornilv=(0,1,-1+-i,0),actualve-i*ev16x4matrixhasrank2withexplicitnonzero2minorandtwoindependentkernelvectors;Bv rank2andSymv rank3. Thuskerparentmatrix=kerBv,andSymvnonzerooutsidevforcesunique kappa=i. Allthreeqembeddingscovered,actualJimagespreserveunorderedintrinsicratios. FormalGaussianconjugationgivesnegativeNakayamasign. ConsequentlyALLothern1ratiosincluding-i,+-1excluded. Retained147outside n1plusnewn1 excludesopposite-i onentirecurrentn!=-1,0,3domain.','retained_verification_scope':'N1fulloriginalexhaustion,T2ASsufficiency/finitecandidateclassification,constructedplaneincidenceand147oppositeratioexclusionareproof/hashcheckedretaineddependencies,notfreshlyallreexecuted. FreshatlasandnewT2actualnumberfieldmatrixproofonly.','remaining':'Otherintrinsicratios kappa!=+-i atgeneraln:properparentOmega open150excluded,butclosedcomplementstillOPEN. n1allratiosnowCOMPLETE,notanunfinishedexception. OriginalPzerooutsideconstructed,otherforms/globalAS4OPEN.','resource_controls':'T2nativeQQpolynomialdegree<=100/40000bit/100kterms/1mproducts;actualdegree<=4,fielddegree6. 120smeaningfulstage/600swhole/2GiB. No finitefieldverificationorheuristicrankisusedinthe newratio proof.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};assert time.monotonic()-st<600;print('PASS_N1_ALL_INTRINSIC_RATIOS_AND_GLOBAL_OPPOSITE_RATIO_GLUE',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'n1allratios/oppositegluecertificate mismatch'
