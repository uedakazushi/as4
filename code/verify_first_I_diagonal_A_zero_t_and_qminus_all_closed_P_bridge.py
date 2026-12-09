#!/usr/bin/env python3
"""Entire A0 closed t/qminus AS exclusions and the actual proper P/cubic bridge."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import M_unit_source
from first_I_diagonal_A_zero_proper_actual_P_and_closed_sources import actual_P,P_unit_bridge,t_zero_source,qminus_source,cubic_leading_source
from first_I_diagonal_A_zero_proper_t_and_qminus_positive import t_zero,qminus,INPUT
P='certificates/'
BASE=P+'first_I_diagonal_A_zero_M_zero_all_closed_and_proper_phase_unique_dimension_two.json.gz'
GLOBAL=P+'first_I_diagonal_parent_A_zero_C_zero_k_zero_original_AS_exclusion_all_closed.json.gz'
FOUR=P+'first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
C0=P+'first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CUT=P+'first_I_diagonal_C_equals_u_k_square_plus_one_zero_original_AS_exclusion_all_closed.json.gz'
CUQ=P+'first_I_diagonal_C_equals_u_k_square_minus_two_k_minus_one_zero_original_AS_exclusion_all_closed.json.gz'
CERT=P+'first_I_diagonal_A_zero_t_and_qminus_all_closed_P_bridge_and_finite_cubic.json.gz'
HELPERS=['first_I_diagonal_A_zero_proper_actual_P_and_closed_sources','first_I_diagonal_A_zero_proper_t_and_qminus_positive','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support','first_I_diagonal_parent_A_zero_unit_source','first_I_diagonal_h_u_split_quadric_frame']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));paths=[BASE,GLOBAL,FOUR,C0,CUT,CUQ]
 for path in paths:
  kept=archive(path)
  for name,h in kept['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 base=archive(BASE);glob=archive(GLOBAL);four=archive(FOUR);fixed=archive(INPUT)
 mu=M_unit_source(base['fresh_positive_Gb_Bezout_frame']);retained=dict(base);retained['fresh_M_unit_unique_phase_and_parameter_necessities']=mu
 pf=actual_P(glob['fresh_A_zero_unit_parent_source'],four['fresh_actual_original15Q_four_source']);pb=P_unit_bridge(pf,retained);ts=t_zero_source(mu);tp=t_zero(ts,fixed);qs=qminus_source(mu,pb);qp=qminus(qs,pb,fixed);cub=cubic_leading_source(mu)
 assert pb['all_P_phase_parity_F_substitution_and_unique_phase_coefficients_exact']and tp['all_char_zero_coefficients_exact']and qp['all_char_zero_coefficients_exact']and cub['all_leading_and_monic_full_coefficients_exact']
 assert time.monotonic()-st<600;signal.alarm(0);pins=paths+[INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_A_ZERO_T_AND_QMINUS_AS_EXCLUSION_ACTUAL_PROPER_P_BRIDGE_AND_FINITE_CUBIC_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLC. Neitherk2+1 norqminus=k2-2k-1 canzero, allclosed/alluroots/negativeNakconjugation. ProperC(u-C)unit originalPunit implies explicit1589termparameterTunit. OnVunit actualH3monicn3necessity gives<=3nroots perr,c,k, <=6normalizedphase/parametercandidatesincludingbothuroots perNaksign, notisomorphismclasses.',
 'fresh_M_unit_unique_phase_and_parameter_necessities':mu,'fresh_actual_proper_principal_P':pf,'fresh_actual_proper_parameter_P_unit_bridge':pb,'fresh_t_zero_actual_parameter_source':ts,'fresh_t_zero_allclosed_positive_unit_identity':tp,'fresh_qminus_zero_actual_parameter_P_source':qs,'fresh_qminus_zero_allclosed_positive_P_unit_identity':qp,'fresh_actual_cubic_leading_and_monic_source':cub,
 'logical_bridge':'193properK*M_Cunit,phaseunique/all14actualparameternecessitiesretained;fresh372nativephase/scalarreplay. Original176global12phase/Cbsourceand177actualproperfourtopretainedliteral. Newfreshglobal12inverse/all288left-rightcoefficients/unitdenominators and48topbackequations, actualsixCSSskew, onlyworkinguniform/diagonalunitcongruences,fullnativePfaff. P=b2*linear4, physicalC=u*c,b=u*bhat,r=u2 givesP=u3*bhat2*linear4r-c,allparities/bothuroots. ActualF(S,bhat)unitrelation anduniqueS/Gphaseproducefixed1589termparameterT=workingunit*originalPonAS,soTunit. No qplus/leadingcubic unit assumed. At t0 full14necessities/sourceqdivision/unitcontentmultiplybacks and fixedD=sumwiIi, D=n(n-1)(n+1)(n-3)r(r-1)(r+1)c(c-1)unit. Bothk=+-i included, allchar0coeffs/nofieldpoles. Atqminus0 full14necessities andactualTqdivision/unitcontentbridge, fixedD*T=sumwiIi,D includesphysicalK/Munitfactors; allsource/product/targetqdivisionmultiplybacks, bothconjugates/nofieldpoles. Contradictions excludepropercases. C0allk179/C=u186-187 andn1/k0retainedgates glueentireA0. Primitive231termH3 n3leadingexact-2r2*t2*V, V=(k2-1)(k3-k2+3k-1)r-(k6+k5+4k4+4k3+3k2-k). OnVunit lcworkingunit;full4coefficientmonicnormalize/multiplyback. nNOTnewunit,A(k)NOTassumedunitglobally. A/Bcoprime checked;V0requiresseparateproof. <=3nroots anduniquephase perr,c,k,finite2uroots=><=6candidatesperNaksign. NoASsufficiency/classificationclaim.',
 'retained_verification_scope':'176/177/179/186/187/193 fixedliteralcertificates/allpinnedhashes retained;oldfullwholeexecutionsnotrepeated. FreshMunit14necessarypolys/Pglobalinverse/actualsixPfaff/parity-F-uniquephasePbridge/t0-qminusfullsourceandpositiveidentities/H3leadingmoniccubic. FixedweightsderivedbyboundedSingulardiscovery0.459s/5.352s,notproof. qplus120STOPafterstd25 andleadingcubic120STOP retainedWIP, noexclusionclaimedthere.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachparameterdegree100/40000bits/100kterms. Noexpectedgoldoverwritten,allfixedclosedcoefficientsnotfinitepoints. ProperP5991products/max3,21,11,8/16bits;parameterPbridge30products/max5,12,7,17/21bits;t0positive58products/max8,14,10,20/222bits;qminuspositive61products/max17,16,18,20/3150bits.',
 'remaining':'AllremainingA0AShasK*M_C*(k2+1)*(k2-2k-1)unit. Properphaseunique/dim<=2 retained193, nowexplicitactualPunitbridgeandconditionalfinitecubic. RemainingproperV0 andVunitparameterlocusrecognition/exclusionOPEN. qplus/leadingcubic closed proper gatesOPEN,do notextend120sstops. NextnaturalN=n+r*c fullforward/inverseshift/physicaln=N-r*c unitimages,moniccubiccoefficientalgebraandallsource/Ptargetremainders;Nneverunit. C=uVunitDelta0curve/otherparents/forms/globalAS4OPEN.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_A_ZERO_T_QMINUS_P_BRIDGE_FINITE_CUBIC',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'A0 t/qminus/P bridge/cubic certificate mismatch'
