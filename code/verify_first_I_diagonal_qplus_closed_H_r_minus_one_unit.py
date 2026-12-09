#!/usr/bin/env python3
"""Fixed closed H-zero,r=-1 AS exclusion and closed-H r+1 unit."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_phase_fibre_five import compute as compute246,CERT as BASE246
from first_I_diagonal_qplus_closed_H_r_minus_one_unit import INPUT,BASE245,original_r_minus_one_source,twelve_QQ_beta_unit
CERT='certificates/first_I_diagonal_qplus_closed_H_zero_r_minus_one_all_original_AS_empty_twelve_QQ_six_phase_beta_unit_global_closed_H_r_plus_one_unit.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_r_minus_one_unit','first_I_diagonal_qplus_closed_H_r_minus_one_unit','verify_first_I_diagonal_qplus_closed_H_phase_fibre_five','first_I_diagonal_qplus_closed_H_phase_fibre_five','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute246();assert previous==archive(BASE246),'fresh246 WHOLE differs from fixed all-closed phase fibre length five proof'
 source=original_r_minus_one_source(previous);unit=twelve_QQ_beta_unit(source,archive(INPUT));assert unit['all_closed_H_zero_r_minus_one_original_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE246,BASE245,INPUT]+['code/'+name+'.py'for name in HELPERS]
 out={'status':'GENERAL_QPLUS_CLOSED_PARENT_H_ZERO_R_MINUS_ONE_ALL_ORIGINAL_AS_EMPTY_TWELVE_LITERAL_QQ_FULL_SIX_PHASE_POSITIVE_BETA_UNIT_GLOBAL_CLOSED_H_R_PLUS_ONE_AS_UNIT_COMPLETE',
 'scope':'Original First I diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates,hunit243/h1,closedPARENTH0. Entire r=-1 closed stratum ASempty, hence r+1 ASunit on entire current closedH0 original ASscope. Not r+1unit outsideH0/not all H0ASempty/not generalqplusASempty/not ASsufficiency/fullAS4.',
 'fresh246_whole_all_closed_original_phase_necessary_fibre_length_five_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_r_minus_one_original15_quadratic_unit_frame_all135_positive_backmaps_and_six_unit_columns':source,
 'fresh_full_six_k2_twelve_literal_QQ_positive_original_beta_AS_unit_identity':unit,
 'all_closed_H_zero_r_minus_one_original_AS_empty':True,
 'r_plus_one_is_AS_unit_on_entire_closed_H_zero_original_general_qplus_AS_domain':True,
 'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariabledegree100/40000bit/100ktermsincludingfullsixcomponentreferenceproductsPLUSallinputsourceandweightterms/2Mconstantcells/physicaleveryactualmonomial2ds+dr+dell<=100anddr+dell<=100. Fullactualk²QQweightsbeforef; actualn,sparents,noκstoragealiases. UnitGaussinversesONLYafterNormexplicitlycheckedasproductofdeclaredκ-independentASunits; noassumedNormofanunknownASunit. Fixednosolver/GF/CRT/RR. DiscoveryQQ(k)[n,s]std/liftwhole120.009sTIMEOUTonlaterunneededtargetsretainedNOTPASS; firstcompleted12weightsBASE²beta-columnverifiedALLsixnativeQQcomponents78products/6638bit/15.850s/48172reference-terms,notinferredfromCASexit. Separatepureactuals8/QQ[n]bounded32profile220x216/rank164/451440cells/inputn8confirmedGFmembershipbutnotusedasproof;initialfile-not-openraceNOTPASSretained,v2correctbenchmark. NoextraCRToptimizationneededbecauseexactnativewitnessalreadyfitsallcaps.',
 'remaining':'AllH0ASexclusion/recognition/generalqplusASexclusion/recognitionOPEN. ClosedH0nowr/r±1ASunits; usegenuineactualJquotientCayleyparentsrho=(r-1)/(r+1),sigma=(s-1)/(s+1),tau=sigma/rho,y=rho²,z=N1/(sr),phasew. ActualJsimultaneouslynegatesrho/sigmaandfixestau,y,z,w. Verifybothwaygraphs/allprovedunitimagesBEFOREearlyoriginalQdescent; preserveoriginalκandphysicalcaps,noκstoragealiases. Fixedparentnecessaryphasefibre<=5remains,notsufficiency/existence/flatness. Otherintrinsicratios/fullcoverage/Koszulity/isomorphisms/otherforms/fullAS4OPEN. Retainall348priorvalidationcommandsandaddthisone,not349fullPASS;oldfivebroadresourcefailuresremain.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_GENERAL_QPLUS_CLOSED_H_R_MINUS_ONE_ALL_AS_EMPTY_TWELVE_QQ_SIX_PHASE_BETA_UNIT_GLOBAL_R_PLUS_ONE_UNIT',time.monotonic()-st,flush=True)
 return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'closed H r-minus-one beta-unit exclusion fixed certificate mismatch'
