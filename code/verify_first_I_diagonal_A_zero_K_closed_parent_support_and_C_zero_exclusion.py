#!/usr/bin/env python3
"""Allclosed K-closed parent support and the C0 closed-K AS exclusion.
Positive originalQ identities, derived units, explicit coefficient map,
and fresh allclosed C0 four-source. No CAS or finite guide in this verifier.
"""
import argparse,hashlib,json,time,resource,signal
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_K_closed_actual_parent_condition import run as condition
from first_I_diagonal_A_zero_K_closed_Q_four_homomorphism import run as coefficient_map
from first_I_diagonal_A_zero_C_zero_all_ratio_two_parent_pivots import run as two
from first_I_diagonal_A_zero_C_zero_all_ratio_four_kernel import run as four
from first_I_diagonal_A_zero_C_zero_all_ratio_original_Q_four import run as Qfour
from first_I_diagonal_A_zero_C_zero_nonzero_k_quadric_unit_frame import run as frame
from first_I_diagonal_A_zero_C_zero_nonzero_k_AS_linear import run as linear
from first_I_diagonal_A_zero_C_zero_K_zero_AS_exclusion import run as exclude
PRIOR='certificates/first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
SEVEN='certificates/first_I_diagonal_parent_A_zero_C_zero_k_zero_original_AS_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_K_closed_original_AS_parent_support_and_C_zero_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_K_closed_actual_parent_condition','first_I_diagonal_A_zero_K_closed_Q_four_homomorphism','first_I_diagonal_A_zero_C_zero_all_ratio_two_parent_pivots','first_I_diagonal_A_zero_C_zero_all_ratio_four_kernel','first_I_diagonal_A_zero_C_zero_all_ratio_original_Q_four','first_I_diagonal_A_zero_C_zero_nonzero_k_quadric_unit_frame','first_I_diagonal_A_zero_C_zero_nonzero_k_AS_linear','first_I_diagonal_A_zero_C_zero_K_zero_AS_exclusion']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive(PRIOR);seven=archive(SEVEN)
 for path in(PRIOR,SEVEN,N1):
  p=archive(path)
  for name,h in p['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 seeds={'parent_A_zero_unit_source':seven['fresh_A_zero_unit_parent_source'],'parent_A_zero_actual_nil_pairing':seven['fresh_actual_nil_pairing'],'parent_A_zero_seven_beta_Q_source':seven['fresh_A_zero_seven_beta_original_Q_source'],'A_zero_C_unit_original_Q_four':old['fresh_actual_original15Q_four_source'],'A_zero_C_unit_quadric_unit_frame':old['fresh_unit_quadric_frame_on_four_source']}
 for filename,value in seeds.items():(ROOT/('work/'+filename+'.json')).write_text(json.dumps(value,indent=2)+'\n')
 c=condition();m=coefficient_map();t=two();f=four();q=Qfour();r=frame();l=linear();e=exclude();assert c['all10_original_positive_Q_and_all_parameter_congruence_coefficients_exact'];assert m['actual_K_image_zero_and_parent_scalar_image_zero'];assert e['all_parameter_congruence_coefficients_exact'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[PRIOR,SEVEN,N1,'code/first_I_diagonal_parent_A_zero_unit_source.py','code/first_I_diagonal_h_u_split_quadric_frame.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_K_ZERO_ORIGINAL_AS_PARENT_SUPPORT_AND_C_ZERO_AS_EXCLUSION_WITH_EXPLICIT_Q_COEFFICIENT_MAP','scope':'FirstI diagonaln!=-1,0,3,regularu,positiveNakayama+i,kappa=i*k,k2!=1,A0,D1,e=C*c+d,K=u2*k-k2-k-1=0. Nativeproofoutside n1;175allratiosgluesn1. NegativeNakayamabyGaussianconjugationwithkappa=-i*k.','fresh_proper_C_unit_K_zero_parent_scalar_necessity':c,'fresh_actual_Q15_coefficient_homomorphism_on_K_and_parent_scalar':m,'fresh_C_zero_two_original_parent_unit_pivots':t,'fresh_allclosed_C_zero_four_kernel':f,'fresh_C_zero_original_Q15_four_source':q,'fresh_C_zero_five_unit_quadrics':r,'fresh_C_zero_actual_blinear_consequences':l,'fresh_C_zero_K_zero_AS_exclusion':e,'logical_bridge':'ActualASbeta=(1-i)*(u2-1)^3/(2u3)*oldb,oldb=workingunit*newb,rankBv2forcesb!=0. ProperC*(u-C)unit retained177four-sourceworksALLk. NewactualpositiveoriginalQcombinationhasSb/FbcoeffsmultiplesKandb2coefficient=workingunit*(k-1)*(n*u*k+C*(3k2+3k+1))+K*H. ThusK0forcesparent_scalarS0withoutinvertingK. OnK0,k*(u2-k-1)=1,so k unit;Kidentitiesderiveu2-3,k2+1,k2+k+1units. ThenR=3k2+3k+1unitfromS0,n/u/k/Cnonzero. Exactmapu2=(k2+k+1)/k,n=-C*R*u/(k2+k+1)keepsbothurootsandconstructsall150originalQcoefficientpairs. C0freshthreeparentunitpivotsgiveallclosedfourkernel;fivepositiveunitQleave10blinearrows. Oneactualrowis4K(Sphase+Fphase)+D*b,withD=n*k*u2*(u2-1)+K*H. Thefirstcoefficientisworkingunit,soatK0,b0contradictsASbeta. k inverseisjustifiedONK0,notglobally. ThereforeC0empty,andANYremainingA0K0ASparentliesonC=u or,ifC!=u,onC=-n*u*k/R withCnonzero,Rnonzero. Noexistence/ASsufficiencyonremainingtwosupportsisclaimed.','retained_verification_scope':'Fulloriginalseven-source176andgeneralall-kproperCfour-source/Q15from177arehash-retainedliteralinputs,notfreshlyallregenerated;theirpositiveEidentityisfullyfreshlymultipliedagainstactualQ. C0parentkernel,originalQ15,fiveframe,blinearidentities,andclosedKAScontradictionarefreshnativechar0. n1allratios175andglobalrankBv2/intrinsicratioatlasretainedproofdependencies. CandidateCAS120sstops,finiteguides,Gbezout/octic-openASsourceareNOTusedasproofhere.','remaining':'K0stillallowsunclassifiedC=uorproperparentC=-n*u*k/R;neitherisclassifiedhere. C0K!=0ASexclusionOPEN,k0done177. GeneralA0K!=0other-ratioASsourceandotherparentclosedOmega/projectiveboundary,otherforms/globalAS4OPEN.','resource_controls':'120smeaningfulstage/600swhole/2GiB;native1mproducts/degree100/40000bits/100kterms. Newmap273500productswithinbounds;noCASinverifier. No capsraised or failedrunsreadasPASS.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}};print('PASS_K_ZERO_ALL_CLOSED_PARENT_SUPPORT_AND_C_ZERO_AS_EXCLUSION','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'Kclosedparent-support/C0exclusioncertificate mismatch'
