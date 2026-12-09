#!/usr/bin/env python3
"""C=u,H0 allclosed AS exclusion and the JH-unit positive F² pivot.
Retain180/181 proof source; fresh H map, four full unit identities,
and all190 originalQ coefficients for the four unit quadric pivots.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_general_affine_r_source import run as general
from first_I_diagonal_A_zero_C_equals_u_H_zero_affine_source import run as closed_source
from first_I_diagonal_A_zero_C_equals_u_H_zero_positive_replay import run as replay
from first_I_diagonal_A_zero_C_equals_u_JH_unit_F_square_frame import run as frame
PRIOR='certificates/first_I_diagonal_C_equals_u_K_zero_original_AS_exclusion_all_closed.json.gz'
J0='certificates/first_I_diagonal_C_equals_u_J_zero_original_AS_exclusion_all_closed.json.gz'
ZERO='certificates/first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
INPUT='research_inputs/first_I_diagonal_C_equals_u_H_zero_allclosed_positive_weights.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_H_zero_original_AS_exclusion_and_JH_unit_F_square_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_H_zero_affine_source','first_I_diagonal_A_zero_C_equals_u_H_zero_positive_replay','first_I_diagonal_A_zero_C_equals_u_JH_unit_F_square_frame']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive(PRIOR)
 for path in(PRIOR,J0,ZERO,N1):
  p=archive(path)
  for name,h in p['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 seeds={'A_zero_C_equals_u_positive_three_S_unit_frame':old['fresh_positive_three_S_unit_frame'],'A_zero_C_equals_u_actual_principal_P_four':old['fresh_actual_P_and_global_phase_inverse'],'A_zero_C_equals_u_all_ratio_original_Q_four':old['fresh_original_Q15_on_four_source']}
 for name,data in seeds.items():(ROOT/('work/'+name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
 g=general();s=closed_source();r=replay(fresh_texts=s['source_texts']);f=frame();assert len(g['source_texts'])==len(s['source_texts'])==18;assert sorted(len(c['modulus_coefficients'])-1 for c in r['actual_three_closed_coefficient_unit_identities'])==[1,1,48];assert f['rank']==4 and f['actual_pivot_columns']==[1,2,3,4];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[PRIOR,J0,ZERO,N1,INPUT,'code/first_I_diagonal_parent_A_zero_unit_source.py','code/first_I_diagonal_h_u_split_quadric_frame.py','code/first_I_diagonal_A_zero_C_equals_u_general_affine_r_source.py','code/first_I_diagonal_A_zero_C_equals_u_K_zero_positive_replay.py','code/first_I_diagonal_A_zero_k_zero_positive_support_replay.py','code/first_I_diagonal_A_zero_k_zero_C_equals_u_positive_replay.py','code/first_I_bounded_sparse_functionfield_weights.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_EQUALS_U_H_ZERO_ORIGINAL_AS_EXCLUSION_AND_JH_UNIT_POSITIVE_F_SQUARE_FRAME_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,scalarNak+i,kappa=i*k,k2!=1,A0D1C=u,H=u2-3k-2=0:NOoriginalAS. Nativeoutside n1/k0,glue175n1/177k0. NegativeNakGaussianconjugationkappa=-i*k. AlsoonC=u,JHunit,k!=0,theoriginalQidealhaspositiveunitpivotsSF,SG,Sb,F2,withoutk2+1inverse.','fresh_general_r_positive_original_source':g,'fresh_closed_H_original_positive_affine_source':s,'fresh_four_allclosed_native_unit_identities':r,'fresh_JH_unit_positive_F_square_quadric_frame':f,'logical_bridge':'Retainedverified180C=uallnonzerokparentfourkernel/Q15/3Sunitpositiveframe. Nativegeneralr18positivenecessitiesandHornerH0 r=3k+2mapkeepsbothuroots. k0excluded177;regularujustifies3k+2,3k+1,k+1units. GenericQQ(k)nativepositiveunit1identitydenONLYworkingfactorsplus2k-1,3k+7,F48. ALLthreeclosedquotientalgebrasdegree1/1/48givefullpositiveunit1identities,all50roots;2k-1isNEVERinvertedglobally,H0includesK0intersectionk1/2andthispointiscovered. ThusH0ASexcluded. OnJHunitletP10=R10_F2/(-16uJ2),P3=R3_F2/(8u2J2);P3-2kP10=(u2-1)JH isfullparameteridentity. alpha=1/(8u2J3(u2-1)H),beta=k/(8uJ3(u2-1)H) givesalphaR3+betaR10 F2coefficient1,allScoeff0,positiveoriginalQweights. FullunitGaussandall190originalQcoefficientsreplayed;rank4pivots1/2/3/4. Combining180K0/181J0/newH0,remainingC=uAShasKJHunitandthisfourunitframe. Noexclusionontheopenframeclaimed.','retained_verification_scope':'180originalparent/Q15/threeSunitframesactualP and181J0allclosedASproof retainedfixedcertificateswithallpinnedhashes,notfresh49s/8sreexecution. Newgeneralr/H0maps,fourpositiveunitidentities,andall190positivefour-unit-framecoefficientsfreshnativechar0.','resource_controls':'120smeaningfulstage/600swhole/2GiB;native1mproducts/degree100/40000bits/100kterms. Generickdegree70,closed48multivaralpha72/max5113bit. Fourframeproducts4287,maxn/u/C/k13/64/0/19. NoCASinverifier,no capraised. H0firstsourcecountassumption17failed;actual18sourceand18weightsretainedbeforenewgold,notrequiredtestdeleted.','remaining':'C=uK0/J0/H0ASexcluded;remainingC=uKJHunitfourmonicQframeASexclusionOPEN. ProperA0K0S0support/otherA0parents/Omega/projectiveboundary/otherforms/globalAS4OPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}};print('PASS_ALL_CLOSED_C_EQUALS_U_H_ZERO_AS_EXCLUSION_AND_JH_UNIT_F_SQUARE',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=uH0ASexclusion/JHunitF2certificate mismatch'
