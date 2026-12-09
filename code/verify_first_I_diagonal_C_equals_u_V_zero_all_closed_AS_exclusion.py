#!/usr/bin/env python3
"""Allclosed V=0 AS exclusion by a bounded polynomial coefficient identity."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors import run as parameter
from first_I_diagonal_A_zero_C_equals_u_V_zero_N_full_core_source import run as source
from first_I_diagonal_A_zero_C_equals_u_V_zero_bounded_N_positive_P_replay import run as replay,INPUT
BASE='certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz'
M0='certificates/first_I_diagonal_C_equals_u_M_zero_original_AS_exclusion_all_closed.json.gz'
T0='certificates/first_I_diagonal_C_equals_u_k_square_plus_one_zero_original_AS_exclusion_all_closed.json.gz'
MINUS='certificates/first_I_diagonal_C_equals_u_k_square_minus_two_k_minus_one_zero_original_AS_exclusion_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_equals_u_leading_cubic_zero_original_AS_exclusion_all_closed.json.gz'
PLUS='certificates/first_I_diagonal_C_equals_u_k_square_plus_two_k_minus_one_zero_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_V_zero_original_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors','first_I_diagonal_A_zero_C_equals_u_V_zero_N_full_core_source','first_I_diagonal_A_zero_C_equals_u_V_zero_bounded_N_positive_P_replay']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));base=archive(BASE)
 for path in(BASE,M0,T0,MINUS,C0,PLUS):
  for name,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 (ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json').write_text(json.dumps(base['fresh_essential_quadratic_algebra_and_module'],indent=2)+'\n');p=parameter();s=source(fresh=p);r=replay(fresh=s);assert s['actual_P_elimination_bridge_all_coefficients_exact']and s['all_N_shift_inverse_r_synthetic_and_unit_coefficients_exact']and s['all_physical_unit_images_exact'];assert r['all_seven_N_and_all_k_coefficients_exact']and r['no_coefficient_field_parameter_poles'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE,M0,T0,MINUS,C0,PLUS,INPUT,'code/first_I_diagonal_h_u_split_quadric_frame.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_V_ZERO_ORIGINAL_AS_EXCLUSION_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1C=u,V=A(k)*u2-B(k)=0:NOoriginalASallclosed. A=(k2-1)(k3-k2+3k-1),B=k6+k5+4k4+4k3+3k2-k. NativeafterretainedkKJHLM*t*c*qminus*qplusunitoutside n1;allclosedgateglue175/177/180-189. Alluroots/negativeNakGaussianconjugation.','fresh_parameter_only_norm_and_minors':p,'fresh_actual_allclosed_V_zero_N_core_source':s,'fresh_allclosed_bounded_positive_P_identity':r,'logical_bridge':'Retained184actualfinitephase/Q/Psource,185M0=>Munit,186t0/187qminus/188c0/189qplusASexclusionsandallhashes. OnremainingAS,Aunit,V0=>r=B/A. ActualsmalllinearBphase=-r*M/2unit;freshactualparameterT=unit*(Bphase*P0-Aphase*P1)equalsunit*Bphase*actualPphaseonAS,soTunit. NewN=nold+rcoordinateisgloballyinvertiblepolynomialshift;NNEVERdeclaredunit. FreshHornerandinverseshiftmultiplybackforallselected13parameterpolys(actualindices0,3..14)andT. Freshr=B/Asyntheticdivisionquotientmultiplybacksandallphysicalunitimages. Derivedworkingnumeratorsoldn=(NA-B)/A,oldn+-1/oldn-3,regularr/K/J/H,Lnew=NB-B+A,Mnew=t(NA+2B)-2(B-A);allfactorizationsverifiedandonlytheseworkingcontentsremoved. EveryASimplies13N-polyszero,normalizedTunit. Ndegree<=6;23N-monomialmultiplesform7coefficientvectorsinQQ[k]. Fixed23polynomialweightidentitytarget=sumWi*sourceholdsall7Ncoefficientsandallkcoefficients,161nativeproducts/maxdegree100/max969bits. Weightsnumericalrationaldenomsonly,nocoefficientfieldpoles;includesallformerlyfiniteF12/F63candidateswithoutselectingroots. ThereforeTzero,contradictsPunit. AllclosedV0ASexcluded,notmerelygenerick.','retained_verification_scope':'184actualoriginalsourcesand185/186/187/188/189closedASexclusionsretainedliteralcertificates/allpinnedhashes,notfreshwholeoldexecutions. Newparameternorm/minors,actualPbridge,Nshift/inverseshift,allrsyntheticmultiplybacks,allphysicalworkingunitmaps/factorizations/normalizations,23coefficientvectors,andfullpositivePidentityfreshnativechar0.','resource_controls':'120smeaningfulstage/600swhole/2GiB;nativeeach1mproducts/eachparameterdegree100/40000bits/100kterms/matrix<=2mcells. OldQQ(k)genericEuclidean100degreeSTOPandoldfunctionfieldmodules120STOPretained. NewQQ[k]Macaulaygeneral-lift120STOPafterannTdegree0;notproof. Bounded707x1101constantcoefficientansatzdiscoveryusedmod1009rank641andexact641x641rationalDixonsolution/full707equations;modularrankisnotproof. Only23fixedweightsandactualsourcefullpolynomialnativeidentityareadopted. Degree100gateunchangedandattained,969bits<=40000;noexpectedgoldoverwritten.','remaining':'ClosedC=uV0ASexclusionCOMPLETE;finite1048candidateupperbound190retainedbutnoASsurvivesthere. RemainingC=uVunitandDelta0curveASrecognition/exclusionOPEN. WithMunitphasefixedandVunitnormn3finitecover;nextuseN=n+rbeforeglobalcubicreductionandboundedconstantcoefficientansatzoverQQ[r,k]ratherthanfailedQQ(k)[r]generalbasis. OtherA0parents/Omega/projectiveboundaries/otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_C_EQUALS_U_V_ZERO_AS_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=uV0allclosedASexclusion certificate mismatch'
