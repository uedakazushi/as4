#!/usr/bin/env python3
"""Allclosed q=k^2+2k-1 C=u AS exclusion, including the prior closed M=0."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors import run as parameter
from first_I_diagonal_A_zero_C_equals_u_q_plus_zero_positive_P_replay import run as replay,INPUT
BASE='certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz'
M0='certificates/first_I_diagonal_C_equals_u_M_zero_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_k_square_plus_two_k_minus_one_zero_original_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors','first_I_diagonal_A_zero_C_equals_u_q_plus_zero_positive_P_replay']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));base=archive(BASE);m0=archive(M0)
 for old in(base,m0):
  for path,h in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,path
 (ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json').write_text(json.dumps(base['fresh_essential_quadratic_algebra_and_module'],indent=2)+'\n');s=parameter();p=replay(fresh=s);assert s['all_normalization_coefficients_exact']and p['actual_P_elimination_bridge_all_coefficients_exact']and p['all_n_r_k_coefficients_exact']and p['all_two_conjugates_retained']and p['no_parameter_poles'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE,M0,INPUT,'code/first_I_diagonal_h_u_split_quadric_frame.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_k_SQUARE_PLUS_TWO_k_MINUS_ONE_ZERO_ORIGINAL_AS_EXCLUSION_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1C=u,k2+2k-1=0:NOoriginalASallclosed. Bothquadraticconjugates/alluroots,negativeNakGaussianconjugation. NativeonremainingkKJHLunitoutside n1andMunit;glue175/177/180/181/182/183and185M0.','fresh_parameter_only_norm_and_minors':s,'fresh_all_two_conjugate_positive_P_elimination_identity':p,'logical_bridge':'Retained184actualfinitequadraticphase/32modulegeneratorsandactualPtargetwithallhashes. Retained185allclosedM0exclusiongivesMunitforAS. SmallactuallinearA+B*zhasB=-r*M/2unit. ActualPphase=P0+P1*zisworkingunittimesoriginalprincipalP. FreshparametereliminationT=workingunit*(B*P0-A*P1)verifiednative;modsmalllinear,T=workingunit*B*Pphase,soTunitforAS. Freshsmalllinearnormand16minorsgive17parameternecessities. Exactsourceandtargetclosedimagesmodq=k2+2k-1withallquotientmultiplybacks. FullpositiveidentityT=sum17WiIi modqverifiedalln/r/kcoefficientsandallproductqdivisions. Weightskdegree<=1,onlynumericalrationaldenominators,bothconjugatesretained,noforeignpoles. ASnecessitiesforceTzero,contradictionwithTunit. ClosedM0andothergatesgluedbyretainedproofs.','retained_verification_scope':'184actualphase/originalQ/Pand185M0exclusionretainedliteralcertificatesandallpinnedhashes,notfresh50s/4swholeexecutions. Parameternorm/minorsfreshnative,actualB/Peliminationbridge,newallclosedsource/targetimagesandpositivePidentityfreshnative.','resource_controls':'120smeaningfulstage/600swhole/2GiB;eachnative1mproducts/degree100/40000bits/100kterms. SeparateV0generalpositiveweightdiscoveryrejecteddegree100gate,notadoptedproof,nocapsraised. Thisnewclosedquadraticidentityhasonlynumericcoefficientdenominators. Noexpectedgoldoverwritten.','remaining':'C=uclosedq=k2+2k-1zeroASexcluded,aswellasclosedK/J/H/L/M/k2+1. RemainingC=uKJHLM(k2+1)q unitASrecognition/exclusionOPEN. V0smallsourceboundednativePASSbutgenericexpandedweightsdegree>100rejected;unexpandedboundedcircuitorfreshopentVfinitecubicparameterreductionnext. ProperA0K0S0/otherA0parents/Omega/projectiveboundaries/otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_C_EQUALS_U_k_SQUARE_PLUS_TWO_k_MINUS_ONE_ZERO_AS_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=uqpluszeroallclosedASexclusion certificate mismatch'
