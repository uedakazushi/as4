#!/usr/bin/env python3
"""C0 all remaining intrinsic ratios: allclosed original-AS exclusion.
Rebuild actual parent/Q15, three positive unit pivots, one beta source,
actual PfP, and five positive scalar identities including ALL 49 poles.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_zero_all_ratio_two_parent_pivots import run as two
from first_I_diagonal_A_zero_C_zero_all_ratio_four_kernel import run as four
from first_I_diagonal_A_zero_C_zero_all_ratio_original_Q_four import run as Qfour
from first_I_diagonal_A_zero_C_zero_nonzero_k_quadric_unit_frame import run as frame
from first_I_diagonal_A_zero_C_zero_nonzero_k_AS_linear import run as linear
from first_I_diagonal_A_zero_C_zero_actual_principal_P_four import run as Pf
from first_I_diagonal_A_zero_C_zero_K_unit_global_G_two_source import run as Gtwo
from first_I_diagonal_A_zero_C_zero_K_unit_AS_one_source import run as one
from first_I_diagonal_A_zero_C_zero_K_unit_scalar_original_source import run as source
from first_I_diagonal_A_zero_C_zero_K_unit_positive_scalar_replay import run as replay
PRIOR='certificates/first_I_diagonal_A_zero_K_closed_original_AS_parent_support_and_C_zero_exclusion_all_closed.json.gz'
SEVEN='certificates/first_I_diagonal_parent_A_zero_C_zero_k_zero_original_AS_exclusion_all_closed.json.gz'
ZERO='certificates/first_I_diagonal_A_zero_all_C_intrinsic_kappa_zero_original_AS_exclusion_all_closed.json.gz'
N1='certificates/first_I_diagonal_n1_all_intrinsic_ratios_and_opposite_ratio_all_closed.json.gz'
INPUT='research_inputs/first_I_diagonal_C_zero_K_unit_allclosed_positive_scalar_weights.json.gz'
CERT='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_zero_all_ratio_two_parent_pivots','first_I_diagonal_A_zero_C_zero_all_ratio_four_kernel','first_I_diagonal_A_zero_C_zero_all_ratio_original_Q_four','first_I_diagonal_A_zero_C_zero_nonzero_k_quadric_unit_frame','first_I_diagonal_A_zero_C_zero_nonzero_k_AS_linear','first_I_diagonal_A_zero_C_zero_actual_principal_P_four','first_I_diagonal_A_zero_C_zero_K_unit_global_G_two_source','first_I_diagonal_A_zero_C_zero_K_unit_AS_one_source','first_I_diagonal_A_zero_C_zero_K_unit_scalar_original_source','first_I_diagonal_A_zero_C_zero_K_unit_positive_scalar_replay']
def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive(PRIOR);seven=archive(SEVEN)
 for path in(PRIOR,SEVEN,ZERO,N1):
  p=archive(path)
  for name,h in p['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 seeds={'parent_A_zero_unit_source':seven['fresh_A_zero_unit_parent_source'],'parent_A_zero_actual_nil_pairing':seven['fresh_actual_nil_pairing'],'parent_A_zero_seven_beta_Q_source':seven['fresh_A_zero_seven_beta_original_Q_source']}
 for name,data in seeds.items():(ROOT/('work/'+name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
 t=two();f=four();q=Qfour();fr=frame();l=linear();p=Pf();g=Gtwo();o=one();s=source();r=replay(fresh_texts=s['source_texts']);assert len(r['actual_closed_coefficient_pole_identities'])==4;assert sorted(len(rec['modulus_coefficients'])-1 for rec in r['actual_closed_coefficient_pole_identities'])==[1,2,2,44];assert time.monotonic()-st<600;signal.alarm(0)
 pins=[PRIOR,SEVEN,ZERO,N1,INPUT,'code/first_I_diagonal_parent_A_zero_unit_source.py','code/first_I_diagonal_h_u_split_quadric_frame.py','code/first_I_diagonal_A_zero_k_zero_positive_support_replay.py','code/first_I_diagonal_A_zero_k_zero_C_equals_u_positive_replay.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_C_ZERO_ALL_OTHER_INTRINSIC_RATIOS_ORIGINAL_AS_EXCLUSION_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,scalarNak+i,kappa=i*k,k2!=1,A0,D1,C0,e=d. Native new proofkKunit outside n1;176 k0,178 K0,175 n1 cover all remaining values. Negative sign by Gaussian conjugate,ratio=-i*k. No n0 statement added.','fresh_C_zero_two_original_parent_unit_pivots':t,'fresh_C_zero_full_four_kernel':f,'fresh_actual_original15Q_four_source':q,'fresh_five_positive_unit_quadrics':fr,'fresh_actual_ten_blinear_consequences':l,'fresh_actual_global12_inverse_and_principal_P_four_source':p,'fresh_global_G_Bezout_and_two_source_no_extra_u_poles':g,'fresh_actual_one_beta_source_and_Q15_P_scalar':o,'fresh_original26_scalar_source_binding':s,'fresh_five_positive_allclosed_scalar_identities':r,'logical_bridge':'AS actualbeta nonzero makes b unit at each geometricpoint. L1 has4K(S+F)+Db. M=L9-3(u2+1)L5/4 hasG0;subtractMS*L1/(4K)gives[0,4*n*k*(u2-1)^3,0,J]. HenceunitF pivot. Gcoeffs L5=-4q,L6=-4r withq=k2+2k-1,r=(2u2+7)q+2(u2-1)(3k-1);(3k+7)(3k-1)=9q+2 yieldsunitG without any foreignu pole. Thusallphases determinedby b overbase+k+K units. Actualoriginal15Qand10positivebeta-linearrows pullback toscalarnecessities. 26sources are workingunit normalizations plus positiveR fromtwo necessary rows;all r=u2 substitutions keep bothuroots. GenericQQ(k)[n,r] nativepositiveidentity equalsK. Its ONLYforeigncoefficientfactors3k+7,k2-2k-1,k2+1,F44eachcoveredbyfullclosedquotientalgebra identity:targetK exceptk2-2k-1targetn. OnAScurrentopenboth n andKnonzero,contradiction. k2+1isNEVER globallyinverted. Glue k0(176/177),K0(178),n1(175). ThereforeC0hasNOoriginalASintheentireother-ratiosdomain.','actual_P_role':'ActualprincipalP=b2*LPverifiedindependentlyandpulledtoonephase. Thefinalnew exclusionusesnecessaryQ-onlypositiveidentities;doesnotneedunprovedPmembership. FailedPmodulesnotproof.','retained_verification_scope':'ActualglobalA0seven/parent/phase/Cb176hash-retainedliteralinputs,notfulloldregeneration. NewC0parentkernel,Q15,fiveframe,tenpositiveblinear,actualP,globalG,Funit,onephase26sources,andfivepositiveidentitiesfreshnativechar0. n1/rankBv2/intrinsicratioatlas andk0/K0 proofs retaineddependencies.','remaining':'C0 complete oncurrentother-ratio domain. A0C!=0 other-ratio properC includingK0 explicitparentS0,C=u,otherOmega closedparents/projectiveboundary,otherforms/globalAS4OPEN. NoallA0orfullAS4exhaustionclaimed.','resource_controls':'120smeaningfulstage/600swhole/2GiB;native1mproducts/degree100/40000bits/100kterms perstage. Allcoefficientpoleembeddingscovered,notnumericalsamples. CAS discoveryonly,notcalledinfixedverifier;no capraised.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}};print('PASS_ALL_CLOSED_C_ZERO_ALL_OTHER_RATIOS_ORIGINAL_AS_EXCLUSION',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C0allother-ratioallclosedASexclusioncertificate mismatch'
