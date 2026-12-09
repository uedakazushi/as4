#!/usr/bin/env python3
"""M0 allclosed original-AS exclusion using the actual principal P identity."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_M_zero_closed_quadratic_source import run as source
from first_I_diagonal_A_zero_C_equals_u_M_zero_positive_P_replay import run as replay,INPUT
BASE='certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_M_zero_original_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_M_zero_closed_quadratic_source','first_I_diagonal_A_zero_C_equals_u_M_zero_positive_P_replay']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));base=archive(BASE)
 for path,h in base['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,path
 (ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json').write_text(json.dumps(base['fresh_essential_quadratic_algebra_and_module'],indent=2)+'\n')
 s=source();p=replay(fresh=s);assert s['actual_rM_minus_tL_equals_Z']and s['actual_q_zero_forced_by_workingunit_L'];assert s['all_Horner_normalization_and_q_division_coefficients_exact'];assert p['all_r_z_k_coefficients_exact']and p['all_two_conjugates_retained']and p['no_parameter_poles'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE,INPUT,'code/first_I_diagonal_h_u_split_quadric_frame.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_M_ZERO_ORIGINAL_AS_EXCLUSION_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1C=u,M=(k2+1)(n+3u2)-2(u2-1)=0:NOoriginalAS,allclosed. NativeonremainingkKJHLunitoutside n1;glue175n1/177k0/180K0/181J0/182H0/183L0. NegativeNakbyGaussianconjugation.','fresh_M_zero_actual_closed_coefficient_source':s,'fresh_all_two_conjugate_positive_principal_P_identity':p,'logical_bridge':'Retained184finitequadraticphasecoverandallactualQ/Pcoordinateseedswithallhashes. Smallactualnecessarylinearhasleading-r*M/2. OnM0,t=k2+1isunitfromt(n+3r)=2(r-1);n=-3r+2(r-1)/t. ExactHornerall16linears/D/actualP,onlyworkingdenoms. Smalllinearconstant=k*q*(r+1)*Z*K2/t,q=k2-2k-1,Z=2k2*r2+(k2+3)r-k2-1. Exactr*M-t*L=Z=>Z=-t*LunitonM0,soq=0. Alltwoconjugatesqrootsarekeptintheformalquadraticcoefficientquotient,nochosenembedding/numericalsamples. ClearonlyworkingM0unitdenominatorsandcontents,reduceeachnumeratorviaqwithfullnativequotientmultiplyback. Sixteennecessarylinearsandactualmonicphasequadraticgive17sourcepolys. NormalizedactualPtargetisworkingunittimesoriginalprincipalP. Nativefullidentitytarget=sum17weights*source modqverifiedallr/z/kcoefficients,rawproductqdivisionsreplayed;weightscoeffkdegree<=1withonlynumericrationaldenoms,no foreignparameterpoles. SourceallzeroforASthereforeactualPzero,contradictsPunit. ThusM0ASexcludedallclosedafterretainedgateglue.','retained_verification_scope':'184actualmonic/17linear/fullC/Pf8sourcesretainedliteralcertificateandallpinnedhashes,notfresh50swholeexecution. NewM0Horner/smallconstant/Lsupport/q2closedimages/unitnormalizationsandpositivePidentityfreshnative.','resource_controls':'120smeaningfulstage/600swhole/2GiB;eachnative1mproducts/degree100/40000bits/100kterms. DiscoveryclosedcoefficientGBnotitselfproof;onlythefixedfullpositivePidentityandactualsourcepullbacksproveexclusion. Noexpectedgoldoverwritten,nocapsraised.','remaining':'C=uK0/J0/H0/L0/M0ASexcluded. RemainingC=uKJHLMunitASrecognition/exclusionOPEN. OnMunitthesmalllinearfixesz;nextpulltheactualPandsmallestnecessarylinears,nativeunivariateparameterpseudo-remaindersratherthanrepeatfailedgeneralGB. ProperA0K0S0/otherA0parents/Omega/projectiveboundaries/otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_C_EQUALS_U_M_ZERO_AS_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=uM0allclosedASexclusion certificate mismatch'
