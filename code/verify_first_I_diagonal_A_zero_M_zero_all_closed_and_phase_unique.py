#!/usr/bin/env python3
"""Allclosed A0 M_C-zero exclusion and the proper normalized phase/parameter bound."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import three_source,r_c_source,unit_frame,Gb_frame,M_zero_source,M_unit_source
from first_I_diagonal_A_zero_proper_M_zero_positive_unit import run as replay,INPUT
P='certificates/'
PROPER=P+'first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
E=P+'first_I_diagonal_A_zero_K_closed_original_AS_parent_support_and_C_zero_exclusion_all_closed.json.gz'
N1=P+'first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
C0=P+'first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CUK=P+'first_I_diagonal_C_equals_u_K_zero_original_AS_exclusion_all_closed.json.gz'
CUJ=P+'first_I_diagonal_C_equals_u_J_zero_original_AS_exclusion_all_closed.json.gz'
CUH=P+'first_I_diagonal_C_equals_u_H_zero_original_AS_exclusion_and_JH_unit_F_square_all_closed.json.gz'
CUL=P+'first_I_diagonal_C_equals_u_L_zero_original_AS_exclusion_and_remaining_beta_pair_all_closed.json.gz'
CUM=P+'first_I_diagonal_C_equals_u_M_zero_original_AS_exclusion_all_closed.json.gz'
CUDIM=P+'first_I_diagonal_C_equals_u_generic_support_and_closed_V_finite_bound_all_closed.json.gz'
K0=P+'first_I_diagonal_A_zero_K_zero_original_AS_exclusion_all_closed_positive_unit.json.gz'
CERT=P+'first_I_diagonal_A_zero_M_zero_all_closed_and_proper_phase_unique_dimension_two.json.gz'
HELPERS=['first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support','first_I_diagonal_A_zero_proper_M_zero_positive_unit','first_I_diagonal_parent_A_zero_unit_source','first_I_diagonal_h_u_split_quadric_frame']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));paths=[PROPER,E,N1,C0,CUK,CUJ,CUH,CUL,CUM,CUDIM,K0]
 for path in paths:
  kept=archive(path)
  for name,h in kept['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 proper=archive(PROPER);prior=archive(E);fixed=archive(INPUT)
 s=three_source(proper['fresh_actual_original15Q_four_source'],prior['fresh_proper_C_unit_K_zero_parent_scalar_necessity']);r=r_c_source(s);f=unit_frame(r);g=Gb_frame(f,r);m0=M_zero_source(g);positive=replay(m0,fixed);mu=M_unit_source(g)
 assert positive['all_char_zero_coefficients_exact']and mu['normalized_phase_unique']and mu['actual_necessary_gcd_text']=='1'
 assert time.monotonic()-st<600;signal.alarm(0);pins=paths+[INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_A_ZERO_M_ZERO_ORIGINAL_AS_EXCLUSION_AND_PROPER_UNIQUE_PHASE_DIMENSION_TWO_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLC. M_C=n*u*(k2+1)+C*(3*u2*(k2+1)-2*(u2-1)) cannotzero. ProperC(u-C)unit normalizedprojectivephaseunique per physicalparameters, necessarylocusdimension<=2;wholeA0 normalizednecessarylocusdimension<=2 using retainedC=u190. Bothuroots/negativeNakGaussianconjugation. NoASsufficiency/isomorphism/globalclassificationclaim.',
 'fresh_actual_three_phase_source':s,'fresh_both_root_r_c_descent':r,'fresh_SG_unit_frame':f,'fresh_positive_Gb_Bezout_frame':g,'fresh_M_zero_closed_qminus_source':m0,'fresh_allclosed_positive_unit_identity':positive,'fresh_M_unit_unique_phase_and_parameter_necessities':mu,
 'logical_bridge':'175n1/177k0 excluded,192wholeA0K0 excluded,179C0 excluded. ProperKunit:178positiveE15QhasFbcoefficient=-4K(k-1)u(u-1)(u+1)(u-C) unit. ASbeta!=0 givesF(S,b); freshall10positiveEcoeffs and all90three-sourceQcoeffs. FullC=u*c,b=u*bhat,r=u2 paritydescent keepsbothuroots; bhatunitnormalize1. SGmonic and qplus/h GbBezout onlyworkingunitdenominators, fullpositive90/96coeffs. NewM=(k2+1)(n+3r*c)-2c(r-1)=M_C/u. Row11=-8(r-1)M*S-4B. OnM0,t=k2+1 unit since2c(r-1)unit; exactn=-c*(3rt-2(r-1))/t, fullphysicaln/boundaryunitimages. Freshconstant=-8k*qminus*(c-1)*K, henceM0AS=>qminus0. Full16rows/G(S)pullbacks and allnormalizations yield14necessities overQQ[k]/qminus, alltwoembeddings. TargetD=r(r-1)(r+1)c(c-1)K*Z*(cZ+t)(cZ-t)(cZ+3t),Z=3rt-2(r-1),isworkingunit. Fixedpolynomialweights giveD2=sumWi*Ii, allsource/product/targetminpolydivisionmultiplybacks and allchar0coeffs; nofieldpoles. Contradiction provesproperM0empty. C0excluded179;C=uM_C=u*M_old excluded180-185 closedgateglue, soentireA0M_C0ASempty. OnremainingproperMunit row11 fixesS, monicGb fixesG, E fixesF, soone normalizedprojectivephase perphysicalparameters. Full16pullbacks yieldparameternecessities; scalarrows2/4 nonzero and gcd1 exactlyQQ[n,r,c,k]. PolynomialringUFD implies commonzeroheight>=2, dimension<=2; dimensionpreserved underchar0fieldextension, so noabsoluteirreducibilityassumed. Finiteu2=rcover preservesdimension;negativeNakconjugate same. C=u190normalizednecessarylocusdim<=1 andC0empty gluewholeA0dim<=2.',
 'retained_verification_scope':'175/177/178/179/180/181/182/183/185/190/192 literal certificates/allpinnedhashes retained; old completeexecutionsnotrepeated. FreshactualEpositiveQ/threephaseQ,both-rootr-cmap,unitSG/Gbpositiveframes,M0nmapandboundaries/constantnecessity,allqminusphasepullbacks,positiveD2identityandMunitphase/16scalarnecessities/coprimegcd exactchar0. Discoveryr-cSingular3.379snotproof;earlieru-CpositiveD120STOPnotproof.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachparameterdegree100/40000bits/100kterms. EarlierQQ(k)[u,C,S]120STOPretainedunchanged;newactualboth-rootr-cdescenthalvesdegreebeforeboundeddiscovery. Fixednativepositiveunitidentity46productsbeforeextraDbridge,maxr,c,S,k29,13,3,13/382bits. Noexpectedgoldoverwritten/nofinitepointsasproof.',
 'remaining':'WholeA0K0 andM_C0ASexcluded;allremainingA0AS hasK*M_Cunit. Properphaseunique and normalizednecessarylocusdim<=2, ASrecognition/exclusionstillOPEN. Exactparameternecessities nowavailableoverQQ[n,r,c,k];nextuseprimitivecubic scalarrow4 andcoprimerow2 viafinitecubiccover/allclosedcoefficientgates, retainingactualPunitbridge. C=uVunitDelta0curveOPEN;otherparent/Omega/projectiveboundary/forms/globalAS4OPEN.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_A_ZERO_M_ZERO_AND_PROPER_UNIQUE_PHASE_DIMENSION_TWO',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'A0M0/uniquephase/dimensiontwo certificate mismatch'
