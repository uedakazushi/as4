#!/usr/bin/env python3
"""Close ALL A0,D1 parents at intrinsic ratio zero, all closed n/u/C.
Fresh unit/unimodular kernels, actual original Q, beta-localized consequences,
and seven full native positive unit identities. No CAS in this verifier.
"""
import argparse,hashlib,json,time,resource,signal
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_parent_A_zero_all_closed_source_audit import run as audit
from first_I_diagonal_A_zero_C_unit_remaining_parent import run as partial
from first_I_diagonal_A_zero_C_unit_four_source import run as four
from first_I_diagonal_A_zero_C_unit_original_Q_four import run as Qfour
from first_I_diagonal_A_zero_C_unit_quadric_unit_frame import run as frame4
from first_I_diagonal_A_zero_k_zero_C_unit_AS_three_source import run as three
from first_I_diagonal_A_zero_k_zero_C_unit_three_quadric_unit_frame import run as frame3
from first_I_diagonal_A_zero_k_zero_C_unit_two_linear_source import run as linear
from first_I_diagonal_A_zero_k_zero_positive_support_replay import run as positive_open,INPUT as INPUT_OPEN
from first_I_diagonal_A_zero_k_zero_C_equals_u_remaining_parent import run as closed_partial
from first_I_diagonal_A_zero_k_zero_C_equals_u_unit_four_kernel import run as closed_four
from first_I_diagonal_A_zero_k_zero_C_equals_u_original_Q_four import run as closed_Q
from first_I_diagonal_A_zero_k_zero_C_equals_u_positive_replay import run as positive_closed,INPUT as INPUT_CLOSED
PRIOR='certificates/first_I_diagonal_parent_A_zero_C_zero_k_zero_original_AS_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_unit_remaining_parent','first_I_diagonal_A_zero_C_unit_four_source','first_I_diagonal_A_zero_C_unit_original_Q_four','first_I_diagonal_A_zero_C_unit_quadric_unit_frame','first_I_diagonal_A_zero_k_zero_C_unit_AS_three_source','first_I_diagonal_A_zero_k_zero_C_unit_three_quadric_unit_frame','first_I_diagonal_A_zero_k_zero_C_unit_two_linear_source','first_I_diagonal_A_zero_k_zero_positive_support_replay','first_I_diagonal_A_zero_k_zero_C_equals_u_remaining_parent','first_I_diagonal_A_zero_k_zero_C_equals_u_unit_four_kernel','first_I_diagonal_A_zero_k_zero_C_equals_u_original_Q_four','first_I_diagonal_A_zero_k_zero_C_equals_u_positive_replay']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive(PRIOR)
 for path in (PRIOR,N1):
  p=archive(path)
  for name,h in p['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 # Fixed literal original seven-source176 is a retained proof input, not
 # falsely counted as a fresh rerun of its 78800-product Q generation.
 seeds={'parent_A_zero_unit_source':'fresh_A_zero_unit_parent_source','parent_A_zero_actual_nil_pairing':'fresh_actual_nil_pairing','parent_A_zero_seven_beta_Q_source':'fresh_A_zero_seven_beta_original_Q_source','parent_A_zero_all_closed_source_audit':'fresh_allclosed_A_zero_source_audit'}
 for filename,key in seeds.items():(ROOT/('work/'+filename+'.json')).write_text(json.dumps(old[key],indent=2)+'\n')
 aa=audit();p=partial(True);f=four();q=Qfour();fr=frame4();t=three();tr=frame3();ll=linear();po=positive_open();cp=closed_partial();cf=closed_four();cq=closed_Q();pc=positive_closed();assert po['all_four_identities_and_fresh_source_bindings_native_char0_exact']and pc['all_three_original_source_positive_identities_and_source_bindings_native_char0_exact'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[PRIOR,N1,INPUT_OPEN,INPUT_CLOSED,'code/first_I_diagonal_parent_A_zero_all_closed_source_audit.py','code/first_I_diagonal_parent_A_zero_unit_source.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ENTIRE_A_ZERO_D_ONE_PROJECTIVE_PARENT_DIVISOR_ORIGINAL_AS_EXCLUDED_AT_INTRINSIC_KAPPA_ZERO_ALL_CLOSED','scope':'FirstI diagonalphysicaln/u,n!=-1,0,3,regularu,originalmainPunitAS,scalarNakayama+i,intrinsicparent e=C*c+d withANY closedC,kappa=0. Allclosed n1gluedby175. GaussianconjugationgivesnegativeNakayamasign.','fresh_allclosed_original_source_audit':aa,'fresh_C_times_u_minus_C_unit_partial_parent':p,'fresh_unimodular_full_four_source':f,'fresh_actual_original15Q_four_source':q,'fresh_unit_quadric_frame_on_four_source':fr,'fresh_AS_necessary_three_source':t,'fresh_unit_quadric_frame_on_three_source':tr,'fresh_actual_blinear_two_coordinate_consequences':ll,'fresh_allclosed_C_times_u_minus_C_unit_AS_exclusion':po,'fresh_C_equals_u_partial_parent':cp,'fresh_C_equals_u_unimodular_four_kernel':cf,'fresh_C_equals_u_actual_original15Q_four_source':cq,'fresh_C_equals_u_allclosed_AS_exclusion':pc,'C_zero_glue':'Retained176excludesC0,kappa0onALLclosedcurrentdomain;notfreshlyreexecuted. C!=0,C!=u newopenchartandC=u newclosedbranchcoverallremainingC.','logical_bridge':'Actualbeta=(1-i)*(u2-1)^3/(2u3)*b,globalrankBv2andunitframe(v,z,e,a)forceb!=0fororiginalAS. Allnewparentkernelstrackunit/unimodularcoordinateextractorsandfullcoverage. OnC*(u-C)!=0,k0positiveblinearQwithunitFbcoefficienteliminatesF. TwoactualunitquadricseliminateGb/SG. EveryremainingS2coefficientisEXACTLYdivisiblebyonechosencontentwithworkingunitquotientdenominator,so13positiveblinearconsequencesvalidEVENcontentzero. Dehomogenizeb=1,s=S/b. Fresh15sources(12linears,onebinaryQ,onecubiclift,oneparameterunitrelation)haveexplicitnativeunitidentityoverQQ(u),u polesONLYstructuraland u2-3,3u2-1,2u2+1. Threeclosedquadraticpositiveidentities overalpha2=3,u=alpha oralpha/3,andalpha2=-2,u=alpha/2coverALL roots. C=u: twoexplicitparentunitpivotsandB-(u2+1)A=1-u2givefourkernel,actualQ15/b2andparameterunitrelationhavegenericnativeunitidentity. ItsONLYextra u poles5u4+8u2+5,6u4-u2-3coveredbytwoquarticquotientalgebraunitidentities,allfourrootsandallcoefficientfieldinversesverifiedbyexplicitnativeEuclid. ThusALLthreeCstrataemptyforAS. n1glue175andnegativeGaussianconjugationcompletecurrentdomain.','retained_verification_scope':'176literaloriginalseven-source,globalrankBv2/intrinsicratioatlas/closedC0exclusionand175n1allratiosareproof/hashretainedinputs,notallfreshlyrerun. Sourceaudit144rows/bothinverses/coveragefresh;allnewfour/three/kernels,actualQ15,theblinearpositiveconsequences,andsevenparameter/phase-polynomialpositiveunitidentitiesarefreshnativechar0. No finitefield/CAS exit code used as proof.','resource_controls':'120spermeaningfulstage/600swhole/2GiB,1mproducts/degree100/40000bits/100kterms. CandidateCASbounded120s/1792MiB,backendinternalproductsunmeasured. Fixed verifierusesnoCAS. NativefieldinversionexplicitEuclidproduct/divisioncountsandallinverseidentitieschecked.','remaining':'AllA0,kappa0 COMPLETE177;A0otherkappa!=0,+-i remainsOPEN,includingk=+-i (intrinsickappa=+-1),whichhaveNOTbeeninverted. Completed+i174/opposite175/n1allratios175/n0classification124retained. OtherclosedparentOmegacomplement,D0projectiveboundarywithoutnewJglue,otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}};print('PASS_ENTIRE_A0_KAPPA_ZERO_ALL_CLOSED_ORIGINAL_AS_EXCLUSION','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'entireA0kappa0certificate mismatch'
