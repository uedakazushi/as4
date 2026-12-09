#!/usr/bin/env python3
"""Actual C=u remainder finite quadratic phase source, all working values.

This proves a necessary finite phase cover, not AS sufficiency or exclusion.
"""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_A_zero_C_equals_u_KJHL_unit_five_frame_affine_r_source import run as affine
from first_I_diagonal_A_zero_C_equals_u_remaining_univariate_Q_source import run as univariate
from first_I_diagonal_A_zero_C_equals_u_remaining_monic_quadratic_linear import run as monic
from first_I_diagonal_A_zero_C_equals_u_remaining_full_univariate_Q_P import run as full
from first_I_diagonal_A_zero_C_equals_u_completed_square_linear_source import run as square
from first_I_diagonal_A_zero_C_equals_u_quadratic_algebra_module_source import run as module
from first_I_diagonal_A_zero_C_equals_u_actual_quadratic_algebra_coordinates import run as coordinates
from first_I_diagonal_A_zero_C_equals_u_actual_twelve_C_r_source import run as twelve
from first_I_diagonal_A_zero_C_equals_u_actual_Pf8_quadratic_algebra import run as pf8
from first_I_diagonal_A_zero_C_equals_u_parameter_norm_and_minors import run as norm
PARENT='certificates/first_I_diagonal_parent_A_zero_C_zero_k_zero_original_AS_exclusion_all_closed.json.gz'
BASE='certificates/first_I_diagonal_C_equals_u_K_zero_original_AS_exclusion_all_closed.json.gz'
PRIOR='certificates/first_I_diagonal_C_equals_u_L_zero_original_AS_exclusion_and_remaining_beta_pair_all_closed.json.gz'
CERT='certificates/first_I_diagonal_C_equals_u_remaining_finite_quadratic_phase_source_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_'+s for s in ['KJHL_unit_five_frame_affine_r_source','remaining_univariate_Q_source','remaining_monic_quadratic_linear','remaining_full_univariate_Q_P','completed_square_linear_source','quadratic_algebra_module_source','actual_quadratic_algebra_coordinates','actual_twelve_C_r_source','actual_Pf8_quadratic_algebra','parameter_norm_and_minors']]

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));parent=archive(PARENT);base=archive(BASE);prior=archive(PRIOR)
 for obj in(parent,base,prior):
  for path,h in obj['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,path
 seeds={'parent_A_zero_unit_source':parent['fresh_A_zero_unit_parent_source'],'A_zero_C_equals_u_actual_principal_P_four':base['fresh_actual_P_and_global_phase_inverse'],'A_zero_C_equals_u_all_ratio_original_Q_four':base['fresh_original_Q15_on_four_source'],'A_zero_C_equals_u_KJHL_unit_quadric_frame':prior['fresh_remaining_KJHL_unit_five_quadric_frame'],'A_zero_C_equals_u_KJHL_unit_beta_pair_kernel':prior['fresh_remaining_actual_beta_linear_unit_pair_two_kernel']}
 for name,data in seeds.items():(ROOT/('work/'+name+'.json')).write_text(json.dumps(data,indent=2)+'\n')
 aa=affine();u=univariate();m=monic();f=full();s=square();q=module();c=coordinates();t=twelve();p=pf8();v=norm()
 assert len(aa['source_texts'])==18 and len(u['actual_univariate_source_records'])==15
 assert m['all_monic_and_linear_positive_coefficients_exact'] and len(f['actual_complete_affine_linear_necessary_rows'])==17
 assert len(q['actual_module_generators'])==32 and c['actual_monic_quadratic_maps_zero']
 assert len(t['actual_polynomial_four_phase_C_r_u'])==12 and len(p['actual_polynomial_first_eight_C_finite_algebra'])==8
 assert v['norm_degree']==[3,6,12] and v['norm_terms']==189 and v['all_normalization_coefficients_exact']
 assert time.monotonic()-st<600;signal.alarm(0)
 pins=[PARENT,BASE,PRIOR,'code/first_I_diagonal_parent_A_zero_unit_source.py','code/first_I_diagonal_h_u_split_quadric_frame.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_WORKING_C_EQUALS_U_REMAINDER_FINITE_QUADRATIC_PHASE_NECESSARY_COVER_COMPLETE','scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,1,3,regularu,positiveNak+i,kappa=i*k,k2!=1,A0D1C=u,k*K*J*H*Lunit. Otherclosedgatesdone175/177/180/181/182/183. Necessaryphasecoveronly;noASsufficiencyorremainingexclusionclaimed.','fresh_five_frame_beta_normalized_r_source':aa,'fresh_actual_one_ratio_univariate_source':u,'fresh_positive_monic_quadratic_and_fifteen_linear_remainders':m,'fresh_S_SF_SG_and_actual_principal_P_remainders':f,'fresh_working_unit_completed_square':s,'fresh_essential_quadratic_algebra_and_module':q,'fresh_actual_four_phase_quadratic_algebra_coordinates':c,'fresh_actual_original_twelve_C_four_source':t,'fresh_actual_first_eight_Pf8_finite_algebra':p,'fresh_parameter_only_norm_and_minors':v,'logical_bridge':'Retained183unitpairgivesprojectiveonephasewithb=u,F=u*f,G=g,r=u2. Positivefiveframehas18nonzeroQrows,15Sfree. Affinekernelpullbackf=B*x-vf*d,g=-A*x-vg*d keepsallparameterpointsbecauseAvf+Bvg=1withoutAor(n+r)inverse. TwoactualleadingcoefficientshaveworkingunitBezout:Q3/C0=quot*P10+(r-1)^2(k+1)^3,Q4/C0=-P10,C0=K*L*(r-1)^4*(k+1)^6. TheirpositivecombinationismonicE=x2+q1*x+q0. FifteenactualSfreeQreducepositivelyto15linears;actualSbunitrowfixesS(x),actualSF/SGcubicQreducewithfullmultiplybacktotwomorelinears. ActualPfPalsoreduced,notdeclaredzero. Workingunitcoordinatez=K*L*(k+1)/r*(2*x+q1) givesz2=K*F88,F88degree(2,5,6),88terms,verifiedallcoefficients. Henceforfixedn,r,k,u,projectivenecessaryphasesarecontainedinfinitefreequadraticcoverandhaveatmosttwo geometricpoints;double-rootfiberskept. Allfourphysicalphasesareexplicitinthisalgebra. The17linearsandtheirphase multiplesgive32nonzerorank2modulegenerators. Normoftheverifiedsmalllinearandits16tworowminorsareparameternecessities,normalizingonlyworkingcontents;norm189termsdegree(3,6,12). IndependentlycomposeactualCbwithretainedgloballyinvertibleold12phasekernel,checkallskewcoefficients,clearuniformworkingdenominatoranddiagonalworkingcontents. Splitu-even/oddcoefficientsretainingu2=r. SubstituteactualfourcoordinatesinfinitealgebraQQ[n,r,k][u,z]/(u2-r,z2-KF88),cleardenominatorsandrowcontents,andrecursivelycomputeactualPf6andfirstPf8withallfourcoefficients. Rank<=6impliesactualPf8zero. Noindependentcoefficientvanishinginualgebraisassumed.','resource_controls':'Eachmeaningfulstage120s;whole600s/2GiB;eachnative1mproducts,eachparameterdegree100,40000bits,100kterms. Genericrank2modulemembershipandseparateparameter-norm/minorGBboth120STOPandnotproofs. FullCdoesnotadmitassumedsimplescalarrowparity;failedclaimdiscarded,allurootsretainedviau2=r. No capsraised or expectedgoldoverwritten.','remaining':'FullAS4OPEN. RemainingC=uparameter-supportexclusion/recognitionOPEN;Pf8isnecessaryonly. NextsplitM=(k2+1)(n+3r)-2(r-1)=0;therek2+1unitderived,notgloballyinverted. ProperA0K0S0/otherA0parents/Omega/projectiveboundaries/otherformsOPEN.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_WORKING_C_EQUALS_U_FINITE_QUADRATIC_PHASE_COVER',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'C=u remaining finite quadratic phase source mismatch'
