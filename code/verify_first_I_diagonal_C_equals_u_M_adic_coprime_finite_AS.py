#!/usr/bin/env python3
"""Bound the entire C=u AS chart by coprime actual M-adic plane minors."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_C_equals_u_Z_zero_M_quadratic_AS_exclusion import compute as compute202,CERT as BASE202
from first_I_diagonal_A_zero_C_equals_u_M_adic_coprime_finite_AS import M_adic_sources,two_coprime_minors_and_reference_monic_cubic
CERT='certificates/first_I_diagonal_C_equals_u_M_adic_coprime_plane_minors_all_closed_finite_AS_bound_15480.json.gz'
HELPERS=['first_I_diagonal_A_zero_C_equals_u_M_adic_coprime_finite_AS','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute202();assert previous==archive(BASE202),'fresh202 full source and positive Z0 exclusion mismatch'
 fresh=M_adic_sources(previous['fresh_actual_M_coordinate_17_necessities_and_P_unit_source']);assert fresh['status']=='ALL_CU_VZ_UNIT_M_ADIC_PARAMETER_SOURCES_EXACT'and len(fresh['records'])==15
 minors=two_coprime_minors_and_reference_monic_cubic(fresh);assert minors['all_closed_parameter_pair_bound']==2580 and minors['all_closed_normalized_AS_candidate_bound_both_u_per_Nak_sign']==15480
 pins=[BASE202,'code/verify_first_I_diagonal_C_equals_u_Z_zero_M_quadratic_AS_exclusion.py']+['code/'+h+'.py'for h in HELPERS]
 assert time.monotonic()-st<600;signal.alarm(0)
 out={'status':'ENTIRE_C_EQUALS_U_ALL_CLOSED_NORMALIZED_ORIGINAL_AS_CANDIDATES_FINITE_BOUND_15480_PER_NAK_SIGN_COMPLETE',
 'scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,C=u,ALLclosedcoefficientvalues/bothuroots/negativeNak. EntireCu normalizedphysicalASnecessarysetfinite<=15480perNaksign. NotASexistence/sufficiency/isoclasscount or globalAS4completion.',
 'fresh202_full_source_Z0_exclusion_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_global_M_adic_actual_14_nonzero_necessities_and_P_unit':fresh,
 'fresh_two_coprime_actual_parameter_minors_and_global_monic_M3':minors,
 'logical_bridge':'Retained175/177and180-191allclosedworkingunitgates/fulloriginal184Q-Pmodule/190actualnormand16minors/191V0empty;202fullfreshcomputeincludingZ0positivek36Pidentityequalsfixedgold. Thusr,k,t,qminus,K,r+1,V,ZallASunitsandactualzLC=-rm/2. Newm=M=t(n+3r)-2(r-1)ASunitandn=(m+2(r-1)-3rt)/t. ActualreferenceQ0m3retained;barQ0=Q0(m0)isanASunit(onlyk2*qminus2*(r+1)*K3*Zupnonzeroscalar). Forall14nonzerootherNecandactualPtargetsubtractrhoQ0,rho=F(m0)/barQ0,denonlyASunits,thenexactlydivideMunitandstriponlyworkingunitcontents;fulloriginalfractionmultiplybacksrecorded. All15becomeMdegree<=2;actualPunitpreserved. LowNecindices13/12/8/11annihilate(1,m,m2). Twothree-rowdeterminants(13,12,8)/(13,12,11)vanish,allrawsixpermutations/productsreplayed,unitcontentsremovedONLYafterfullmultiplyback. PrimitiveparameterpolysQQ[r,k]totaldegrees43/60,gcd1=>nocommoncurveoveranychar0algclosedextension;Bezout<=2580affinepairs. ReferenceQ0m3LCASunitfromVunit,allmoniccoefficientsandworkingden/reconstructionverified=>atmost3m/parameterpair. Physicalnunique,mASunitactualzLC=>normalizedphaseunique190;u2=r=>atmost2uroots. Bound2580*3*2=15480perNaksign. Noassumedgenericparameter/nonunitinverse/closedrootomission.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms. Fresh202fullreplayretained,globalM-adic819products/maxm,r,k8,35,57/56bits. Twominorsandmonicreferencecubicfullynative;noresultantexpandedpast100,noCASfieldlift/nocharpsampleintheproof. Bezoutisstandardalgebraicdegreeargumentfromliteralfinitepolys43/60coprimegcd,notcoefficientcalculationofdegree2580.',
 'remaining':'EntireCuASnecessarysetfinite,notyetASexcluded/recognized/isomorphismclassified. ProperA0V0finite484201/properZ0/openVZ/otherparents/Omega/boundaries/forms/globalAS4OPEN. ProperZ0naturalellunitandW(p,k)closedcurve/quarticleadingboundaryactualsourceprobesareseparateWIP,noclaimfromthemhere.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_ENTIRE_CU_ALL_CLOSED_FINITE_AS_BOUND_15480',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'entireCuM-adiccoprimefiniteAS certificate mismatch'
