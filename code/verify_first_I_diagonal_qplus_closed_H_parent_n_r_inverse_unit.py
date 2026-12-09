#!/usr/bin/env python3
"""Fixed closed H parent n=1+r+r^-1 exclusion without unknown L2 norm."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_closed_H_r_minus_one_unit import compute as compute247,CERT as BASE247
from first_I_diagonal_qplus_closed_H_parent_n_r_inverse_unit import INPUT,BASE246,BASE245,BASE244,matched_sources,original_closed_parent_one_phase,eleven_QQ_actual_unit
CERT='certificates/first_I_diagonal_qplus_closed_H_parent_n_r_inverse_all_original_AS_empty_eleven_QQ_actual_kappa_unit_target_global_parent_mR_unit.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_parent_n_r_inverse_unit','first_I_diagonal_qplus_closed_H_parent_n_r_inverse_unit','verify_first_I_diagonal_qplus_closed_H_r_minus_one_unit','first_I_diagonal_qplus_closed_H_r_minus_one_unit','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute247();assert previous==archive(BASE247),'fresh247 WHOLE differs from fixed closed-H r+1 parent unit'
 original,J,chain=matched_sources(previous);source=original_closed_parent_one_phase(original,J);unit=eleven_QQ_actual_unit(source,archive(INPUT));assert unit['all_closed_H_zero_n_minus_one_minus_r_minus_inverse_r_original_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE247,BASE246,BASE245,BASE244,INPUT]+['code/'+name+'.py'for name in HELPERS]
 out={'status':'GENERAL_QPLUS_CLOSED_H_PARENT_N_EQUALS_ONE_PLUS_R_PLUS_INVERSE_R_ALL_ORIGINAL_AS_EMPTY_ELEVEN_LITERAL_QQ_ACTUAL_KAPPA_DEPENDENT_AS_UNIT_TARGET_WITHOUT_UNKNOWN_NORM_GLOBAL_PARENT_MR_AS_UNIT_COMPLETE',
 'scope':'Original First I diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates,hunit243/h1,closedPARENTH0. Entire n=1+r+1/r closed parent stratum ASempty; thereforemR=n-1-r-1/randpolynomialunitmultiple r*n-r²-r-1ASunitsonALLcurrentH0ASscope. NotoutsideH0/notentireH0ASempty/notgeneralqplusASempty/notASsufficiency/fullAS4.',
 'fresh247_whole_closed_H_r_minus_one_AS_empty_global_r_plus_one_unit_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_matched_original_parent_hash_chain':chain,
 'fresh_closed_parent_n_graph_actual_J_X_graph_original15_B_cubics_prescribed_three_pivots_actual_L2_unit':source,
 'fresh_full_k2_eleven_literal_QQ_positive_actual_kappa_dependent_AS_unit_identity':unit,
 'all_closed_H_zero_n_equals_one_plus_r_plus_inverse_r_original_AS_empty':True,
 'n_minus_one_minus_r_minus_inverse_r_AS_unit_on_entire_closed_H_zero_original_AS_domain':True,
 'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualvariables100/40000bit/100ktermsincludingallphase/referencecoefficientrowsANDsourceweightterms/2Mconstantcells/physicaleveryactualmonomial2ds+dr+dell<=100anddr+dell<=100. ActualB=b/(s+1)genuinephasearrays,nactualclosedgraphnotκstoragealias. FULLk²literalQQpositiveidentitybeforef. Prescribed3ordinaryunitpivotsONLY,noNormsearchofactualT=L2primitive; itsASunitpropertycomesfrompositiveL1*B+L2*B²referencewithL1/Bunits. UnknownκNormTneverassumedunitorinverted,Tnotinverted. Fixednosolver/GF/CRT/RR. DiscoveryQQ(k)[s,r]11scalarideal4.534sproducedBASE*Ttargetratherthanunnecessarilystrongunitideal1. Fullnative17products/3755bit/10599reference-terms2.135s; sourceprototype10427products/28bit5.777sretained. InitialseparateXauditexpectedconstantcoefficientsweresign-reversedandassertrejected; onlyexpectedauditcorrectedbeforegeneration,v2actual3coefficientgraph89products2bit.231sPASS, allfailuresretained.',
 'remaining':'EntireH0ASexclusion/recognition/generalqplusASexclusion/recognitionOPEN. InactualJproductCayleyinvariants rho=(r-1)/(r+1),x=((s-1)/(s+1))*rho,y=rho²,z=N1/(sr),newmRunitimageisK=z*(y-x²)*(1-y)+4*x*(x*(1+y)-2*y),unitafterknownunitdenominator. Nativeinvariantphasebasis/evenodddescent/rank5fourphase(1,B,B²,TB)frameexistsWIP; addNEWPROVEDparentunitKandseeksmallerpositiveunitmoduleorremainingparentsupport,notcoordinate-onlyprogress. Originalκretained,rhoactualJcovernotκalias. Fixedparentnecessaryphasefibre<=5remains,notsufficiency/existence/flatness. Otherintrinsicratios/fullcoverage/Koszulity/isomorphisms/otherforms/fullAS4OPEN. Retainall349priorvalidationcommandsandaddthisone,not350fullPASS;oldfivebroadresourcefailuresremain.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_GENERAL_QPLUS_CLOSED_H_PARENT_N_R_INVERSE_AS_EMPTY_ELEVEN_QQ_ACTUAL_UNIT_GLOBAL_PARENT_MR_UNIT',time.monotonic()-st,flush=True)
 return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'closed H parent n-r inverse actual-unit exclusion fixed certificate mismatch'
