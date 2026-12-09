#!/usr/bin/env python3
"""C=u,u²-2k-1=0: allclosed original-AS exclusion in the K-unit branch.
Retain verified180 all-ratio parent/positiveQ frames; freshly map all18
original positive rows to independentr and closedJ, then three unit proofs.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_general_affine_r_source import run as general
from first_I_diagonal_A_zero_C_equals_u_J_zero_affine_source import run as closed_source
from first_I_diagonal_A_zero_C_equals_u_J_zero_positive_replay import run as replay
PRIOR='certificates/first_I_diagonal_C_equals_u_K_zero_original_AS_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
INPUT='research_inputs/first_I_diagonal_C_equals_u_J_zero_allclosed_positive_weights.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_J_zero_original_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_general_affine_r_source','first_I_diagonal_A_zero_C_equals_u_J_zero_affine_source','first_I_diagonal_A_zero_C_equals_u_J_zero_positive_replay']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive(PRIOR)
 for path in(PRIOR,N1):
  p=archive(path)
  for name,h in p['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 seeds={'A_zero_C_equals_u_positive_three_S_unit_frame':old['fresh_positive_three_S_unit_frame'],'A_zero_C_equals_u_actual_principal_P_four':old['fresh_actual_P_and_global_phase_inverse']}
 for name,data in seeds.items():(ROOT/('work/'+name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
 g=general();s=closed_source();r=replay(fresh_texts=s['source_texts']);assert len(g['source_texts'])==18 and len(s['source_texts'])==17;assert sorted(len(c['modulus_coefficients'])-1 for c in r['actual_two_closed_coefficient_unit_identities'])==[1,41];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[PRIOR,N1,INPUT,'code/first_I_diagonal_parent_A_zero_unit_source.py','code/first_I_diagonal_h_u_split_quadric_frame.py','code/first_I_diagonal_A_zero_C_equals_u_K_zero_positive_replay.py','code/first_I_diagonal_A_zero_k_zero_positive_support_replay.py','code/first_I_diagonal_A_zero_k_zero_C_equals_u_positive_replay.py','code/first_I_bounded_sparse_functionfield_weights.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_J_ZERO_ORIGINAL_AS_EXCLUSION_COMPLETE_ON_K_UNIT_BRANCH','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,scalarNak+i,kappa=i*k,k2!=1,A0D1C=u,J=u2-2k-1=0. Nativeoutside n1;175gluesn1. Regularuimpliesk,2k+1,k+1units;K=k2-1unit. NegativeNakbyGaussianconjugationkappa=-i*k.','fresh_general_r_positive_affine_source':g,'fresh_closed_J_original_positive_source':s,'fresh_three_allclosed_native_positive_unit_identities':r,'logical_bridge':'Verified180 allnonzerokC=u fullparentfourkernel/actualbeta andSF/SG/SbpositiveQframes retainedliteralhashes. ASb!=0=>normalizeS=s,F=u*f,G=g,b=u. Freshuniformrowdenominatorandparitymapr=u2keepbothuroots,multiplyingonlyworkingunits. All18positiveQnecessities mapped;closedJ r=2k+1viaexactHorner,oneidenticallyzerorowdrops,17necessarypolysremain. WorkingunitcontentONLYn/n+-1/n-3,k/k+-1,2k+1;thelast=u2isunitbyregularu. NoKork2+1inversion. GenericQQ(k)[n,s,f,g]fullnativepositiveunit1hasONLYforeigncoefficientpoles3k+7,F41. Closedquotientalgebrasdegree1/41givefullnativepositiveunit1identitiesall42roots. ThereforeoriginalAScannotexist. SinceJ0=>K=k2-1nonzero,thisclosesagenuinepreviouslyopenKunitcurve.','retained_verification_scope':'All-ratioC=uoriginalparentfourkernel,Q15andthreepositiveunitframes/actualP180retainedproofandliteralcertificatewithallpinnedhashes,notfresh49sreexecution. Newgeneralr18sourceandclosedJ17sourceunitmapsandthreepositiveidentitiesfreshnativechar0. GlobalASbeta andn1classificationretaineddependencies.','resource_controls':'120smeaningfulstage/600swhole/2GiB;native1mproducts/degree100/40000bits/100kterms. Genericnativekdegree57;closed41allcoefficientswithoutnumericalsampling. NoCASinverifier. Priorwholegeneralr15sourceCAS120STOPandmodestm=n+rpreconditioningpreservedWIP;notproofandno capextended.','remaining':'C=uK0excluded180,C=uJ0excluded181. OtherC=uKJunitASexclusionOPEN;properA0K0S0support/otherA0Kunitparents/Omega/projectiveboundary/otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}};print('PASS_ALL_CLOSED_C_EQUALS_U_J_ZERO_ORIGINAL_AS_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=uJ0allclosedASexclusioncertificate mismatch'
