#!/usr/bin/env python3
"""L0 allclosed original-AS exclusion by a bounded native positive circuit;
remaining KJHL-unit five-Q frame and actual F/G unit-pair two-kernel.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_KJH_unit_four_frame_affine_r_source import run as general
from first_I_diagonal_A_zero_C_equals_u_L_zero_four_frame_affine_source import run as closed_source
from first_I_diagonal_A_zero_C_equals_u_L_zero_one_beta_source import run as one
from first_I_diagonal_A_zero_C_equals_u_L_zero_primitive_division_circuit import run as circuit
from first_I_diagonal_A_zero_C_equals_u_KJHL_unit_quadric_frame import run as frame
from first_I_diagonal_A_zero_C_equals_u_KJHL_unit_beta_pair_kernel import run as pair
BASE='certificates/first_I_diagonal_C_equals_u_K_zero_original_AS_exclusion_all_closed.json.gz'
PRIOR='certificates/first_I_diagonal_C_equals_u_H_zero_original_AS_exclusion_and_JH_unit_F_square_all_closed.json.gz'
J0='certificates/first_I_diagonal_C_equals_u_J_zero_original_AS_exclusion_all_closed.json.gz'
ZERO='certificates/first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
INPUT='research_inputs/first_I_diagonal_C_equals_u_L_zero_bounded_primitive_division_circuit.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_L_zero_original_AS_exclusion_and_remaining_beta_pair_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_KJH_unit_four_frame_affine_r_source','first_I_diagonal_A_zero_C_equals_u_L_zero_four_frame_affine_source','first_I_diagonal_A_zero_C_equals_u_L_zero_one_beta_source','first_I_diagonal_A_zero_C_equals_u_L_zero_primitive_division_circuit','first_I_diagonal_A_zero_C_equals_u_KJHL_unit_quadric_frame','first_I_diagonal_A_zero_C_equals_u_KJHL_unit_beta_pair_kernel']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive(PRIOR);base=archive(BASE)
 for path in(BASE,PRIOR,J0,ZERO,N1):
  p=archive(path)
  for name,h in p['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 seeds={'A_zero_C_equals_u_JH_unit_F_square_frame':old['fresh_JH_unit_positive_F_square_quadric_frame'],'A_zero_C_equals_u_actual_principal_P_four':base['fresh_actual_P_and_global_phase_inverse'],'A_zero_C_equals_u_all_ratio_original_Q_four':base['fresh_original_Q15_on_four_source']}
 for name,data in seeds.items():(ROOT/('work/'+name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
 g=general();s=closed_source();b=one();c=circuit(fresh=b['actual_primitive_scalar_source_texts']);f=frame();p=pair();assert len(g['source_texts'])==len(s['source_texts'])==19;assert c['all_r_k_coefficients_exact']and c['no_parameter_poles'];assert f['rank']==5 and f['actual_pivot_columns']==[1,2,3,4,5];assert p['all_two_zero_four_extractor_nine_coverage_and10_original_Q_coefficients_exact'];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[BASE,PRIOR,J0,ZERO,N1,INPUT,'code/first_I_diagonal_parent_A_zero_unit_source.py','code/first_I_diagonal_h_u_split_quadric_frame.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_L_ZERO_ORIGINAL_AS_EXCLUSION_AND_REMAINING_BETA_UNIT_PAIR_KERNEL_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,positiveNak+i,kappa=i*k,k2!=1,A0D1C=u,L=n*u2+u4-u2+1=0:NOoriginalAS. NewproofonKJHunitoutside n1/k0,glue180K0/181J0/182H0/175n1/177k0. NegativeNakGaussianconjugationkappa=-i*k. RemainingAShasKJHLunit,fivepositiveQpivotsandunit-pairF/G/bkernel.','fresh_actual_four_unit_frame_general_r_affine_source':g,'fresh_closed_L_Horner_original_source':s,'fresh_closed_L_actual_one_beta_source':b,'fresh_allclosed_bounded_positive_scalar_circuit':c,'fresh_remaining_KJHL_unit_five_quadric_frame':f,'fresh_remaining_actual_beta_linear_unit_pair_two_kernel':p,'logical_bridge':'Retained182fourunitQframe/180actualQ15andP. OnremainingAS,KJHunit,beta!=0. Freshparitymap(S,F,G,b)=(s,u*f,g,u),r=u2keepsbothuroots. L0=>n=-(r2-r+1)/r,exactHornerclearsONLYrpowerandworkingunitcontents; n0outsidecurrentdomain=>r2-r+1unit,n1glue=>r2+1unit,n+-1/n3correspond(r-1)2/(r+1)2. Twoactualnecessarylinearrows4/10haveunitdet=-32k(k-1)(r+1)J*K(r-1)2(k+1)3r3. Explicit2x2inversefixesf/g;actualSbrowfixess,allworkingunitdenoms. NineteenoriginalpositiveQevaluate15nonzeroscalarnecessitiesinQQ[r,k]. TenverifiedpositiveintermediatesHj=sumUiIj,eachnumericalprimitivepartverified. Nativecost-orderedDPdivisionofunitD2bytheseprimitivepolysuses372steps<=435aprioribound,totaldegree<=28,allcoefficients<=40000bits. FinalfullmultiplybackD2=sumqHprimexact. D=productallcurrentworkingunitsr/r+-1/r2-r+1/r2+1/k/k+-1/K/J/H isunit,contradiction. NoQQ(k)exceptionalpoles. SeparatelyonKJHLunit,FGunitpivotfromLcoefficientgives5positiveQpivotsSF/SG/Sb/F2/FG. Oneactualblinearrowwithworkingunitcommonfactorhas[FcoefA=rJ(n+r)-U,Gcoefu*(A+(k+1)r(n+r)2),bcoefD0],U=(r-1)(k+1). ExplicitpolynomialpairBezoutgives1withoutAor(n+r)inverse. Fulltwo-kernel/extractor/coverageandpositiveQ10coefficientsnativeexact. ThusremainingASisprojectivelyonefreephaseplusnonzerobeta;noASexclusiononopenratioyet.','retained_verification_scope':'180all-ratiooriginalparent/Q15and182fourunitframe plusclosedK/J/Hproofs retainedfixedcertificatesandallhashes,notfresh49s/47sreexecution. Newfour-frameparity/L0maps,unitlinearsolve,all19Qscalarpullbacks,all10positivecircuitnodes/nativeD2division,fiveunitframeandunit-pairkernelfreshnativechar0.','resource_controls':'120smeaningfulstage/600swhole/2GiB;native1mproducts/degree100/40000bits/100kterms. OldwholeL0phaseideal120STOP;expandedpositiveweights120STOP;oldCAS-targetlift95kbitsrejectedby40000gate. NewrepresentationkeepssameverifiedHtraces,normalizesnumericalcontentsandusesboundednativedivision,neveroldhugeweights;no capsraised or expectedgoldoverwritten. Allclosedparamidentity,no numericalsamples.','remaining':'C=uK0/J0/H0/L0ASexcluded. RemainingC=uKJHLunitandoneprojectiveratioASrecognition/exclusionOPEN. ProperA0K0S0parent/otherA0parents/Omega/projectiveboundary/otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}};print('PASS_ALL_CLOSED_C_EQUALS_U_L_ZERO_AS_EXCLUSION_AND_REMAINING_BETA_PAIR',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=uL0allclosedASexclusion/remainingunitpaircertificate mismatch'
