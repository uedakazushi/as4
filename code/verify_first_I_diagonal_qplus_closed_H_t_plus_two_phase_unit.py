#!/usr/bin/env python3
"""Fixed original H=0,t=-2 AS exclusion and second actual phase unit."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit import compute as compute244,CERT as BASE244
from first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit import INPUT,closed_original_source,fourteen_positive_unit
CERT='certificates/first_I_diagonal_qplus_closed_H_zero_true_t_minus_two_all_original_AS_empty_fourteen_QQ_parent_unit_global_t_plus_two_phase_unit.json.gz'
HELPERS=['verify_first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit','first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit','verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit','first_I_diagonal_qplus_h_one_closed_H_phase_unit','first_I_diagonal_qplus_r1_h0_finite_two_phase','first_I_diagonal_A_zero_V_zero_global_two_annihilators','first_I_diagonal_h_u_split_quadric_frame']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute244();assert previous==archive(BASE244),'fresh244 WHOLE differs from fixed closed H phase L unit'
 source=closed_original_source(previous);unit=fourteen_positive_unit(source,archive(INPUT));assert unit['all_closed_H_zero_true_t_minus_two_original_AS_empty'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE244,INPUT]+['code/'+name+'.py'for name in HELPERS]
 out={'status':'GENERAL_QPLUS_CLOSED_PARENT_H_ZERO_TRUE_T_MINUS_TWO_ALL_ORIGINAL_AS_EMPTY_FOURTEEN_LITERAL_QQ_PARENT_UNIT_GLOBAL_T_PLUS_TWO_AND_TWO_S_PLUS_ONE_H_MINUS_BETA_PHASE_UNIT_COMPLETE',
 'scope':'Original First I diagonal mainPunitAS,n!=-1,0,1,3,regularu,D1,Aunit,actualkappa=i*k,f=k²+2k-1allconjugates; hunit243,h1; closedPARENTH0, L=(s+1)-bunit244,t=b/L. ExcludeALLclosedt=-2andprove(t+2),2(s+1)-bunitsonALLcurrentH0ASscope. Not all H0ASempty/not general qplusASempty/not ASsufficiency/fullAS4.',
 'fresh244_whole_actual_J_reference_closed_H_b_equals_s_plus_one_AS_empty_and_L_phase_unit_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_closed_t_minus_two_actual_J_X_b_graphs_original_all15_early_actual_n_scalar_source':source,
 'fresh_full_k2_fourteen_literal_QQ_positive_parent_unit_identity':unit,
 'all_closed_H_zero_true_t_minus_two_original_AS_empty':True,
 't_plus_two_AS_unit_on_entire_closed_H_zero_original_AS_domain':True,
 'two_s_plus_one_h_minus_beta_AS_unit_on_entire_closed_H_zero_original_AS_domain':True,
 'resource_controls':'Eachstage120s/whole600s/2GiB/1mproducts/actualdegrees100/40000bit/100ktermsincludingallphase/referencecoefficientrows/2Mconstantcells/physicaleachactualmonomial2ds+dr+dell<=100anddr+dell<=100. Noκstoragealias. Originalactualnkept; EARLYX/bgraphsimplifiesbeforelargeinverseN1coordinateexpressions. Fullk²QQweightidentitybeforef. Onlyprovedκ-independentunitdenominators, noNormofunknownASunit; fixedusesnoGF/CRT/RR/solver. Discoverypriorq2v5/r32profile172x504/1133652cellsall3remaindersnonzeroandQQ3variableideal120.111sTIMEOUTretainednotextended. Differentactualncoordinateprofile n1s5/r32,152x336/rank130/1082088cells/inputr20/canonicalr5,81primes2430bits/966coefficients115.361s,reconstructionfullQQ15products1135bit/.730s. Fixed14literalweightsandpositiveoriginalgraphsONLY.',
 'remaining':'EntireparentH0ASexclusion/recognitionandgeneralqplusASexclusion/recognitionOPEN. OnH0,t,t+1,t+2nowASunits; q=sr/N1,v=s/rgenuineparentchartkeepsactualk. Existingoriginal15q/v/tonephasepolynomialsourceisnativeWIP,notnewfixedglobalH0proof. ItsqcoefficientunitGausswithknowncolumnunitsrank0; do not claimcoefficientwisevanishingofpolynomialsatafixedq. Findsmallpositiveq-leading/phasecoefficientsyzygyoruseactualsymmetries. Hunit/Eunit/Zunitnotassumedoutsideprovedscope. Otherintrinsicratios/fullcoverage/ASsufficiency/Koszulity/isomorphisms/otherforms/fullAS4OPEN. Retainall346priorvalidationcommandsandaddthisone,not347fullPASS;oldfivebroadresourcefailuresremain.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_GENERAL_QPLUS_CLOSED_H_TRUE_T_MINUS_TWO_AS_EMPTY_FOURTEEN_QQ_UNIT_GLOBAL_T_PLUS_TWO_PHASE_UNIT',time.monotonic()-st,flush=True)
 return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'closed H true t-minus-two phase unit fixed certificate mismatch'
