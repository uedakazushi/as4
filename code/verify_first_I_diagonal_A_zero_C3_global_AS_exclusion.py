#!/usr/bin/env python3
"""Exclude all three closed C3 roots on the entire original A0 AS parent."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_open_quadratic_finite_leading_boundary import compute as compute206,CERT as BASE206
from verify_first_I_diagonal_A_zero_Z_zero_ell_adic_finite_AS import compute as compute205,CERT as BASE205
from first_I_diagonal_A_zero_C3_global_unit_positive_P import INPUT,true_M_actions,scale_M_actions,true_ell_actions,closed_field_source,positive,V_zero_empty_on_C3
CUC3='certificates/first_I_diagonal_C_equals_u_leading_cubic_zero_original_AS_exclusion_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_C3_zero_entire_all_C_original_AS_exclusion_all_closed_positive_P_global_A_kappa_unit.json.gz'
HELPERS=['first_I_diagonal_A_zero_C3_global_unit_positive_P','first_I_diagonal_A_zero_open_M_adic_quadratic_finite_leading_boundary','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old206=compute206();assert old206==archive(BASE206),'fresh206M0unit/fullsourcequadraticcover mismatch';old205=compute205();assert old205==archive(BASE205),'fresh205ell0unit/fullsourceclosedZfinite mismatch'
 for path in [CUC3,C0]:
  for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 fixed=archive(INPUT);M=true_M_actions(old206);assert len(M['records'])==16;scaled=scale_M_actions(M,old206['fresh_all_actual_H3_and_14_small_necessities_P_in_M_p_c_units']);openfield=closed_field_source(scaled,'C3');assert [r['owner']for r in M['records'][:-1]]==fixed['open']['source_owners'];openP=positive(openfield,fixed['open'],scaled['working_unit_texts'],'open_KVZ')
 ell=true_ell_actions(old205['fresh_global_VW_unit_ell_adic_11_necessities_and_actual_P_unit']);assert len(ell['records'])==11;Zfield=closed_field_source(ell,'C3');assert [r['owner']for r in ell['actual_module_records'][:-1]]==fixed['Z_zero']['source_owners'];ZP=positive(Zfield,fixed['Z_zero'],ell['working_unit_texts'],'Z_zero_one');Vempty=V_zero_empty_on_C3();assert Vempty['all_closed_C3_V_zero_physically_empty']
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE206,BASE205,CUC3,C0,INPUT,'code/verify_first_I_diagonal_A_zero_open_quadratic_finite_leading_boundary.py','code/verify_first_I_diagonal_A_zero_Z_zero_ell_adic_finite_AS.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ENTIRE_A_ZERO_ALL_C_ALL_THREE_CLOSED_C3_ROOTS_ORIGINAL_AS_EXCLUDED_AND_GLOBAL_A_KAPPA_AS_UNIT_COMPLETE',
 'scope':'FirstIdiagonaloriginalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLC,ALLclosedphysicalcoefficients/bothuroots/negativeNak. C3=k3-k2+3k-1=0hasNOoriginalASatALL3conjugateroots. HenceC3andA_kappa=(k2-1)*C3areASunitsTHROUGHOUTentireworkingA0parent,notonlyCuorV0. qplusproperglobalgateSTILLOPEN;noCuonlygateusedonproper.',
 'fresh206_full_M0_unit_source_quadratic_cover_sha256':hashlib.sha256(json.dumps(old206,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh205_full_Z_W_unit_source_and_ell_adic_finite_sha256':hashlib.sha256(json.dumps(old205,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_open_true_M_M2_actions_actual_fifteen_necessities_P':M,
 'fresh_open_physical_h_p_s_unit_scaling':scaled,
 'fresh_open_all_three_C3_closed_field_actual_Q_P_source':openfield,
 'fresh_open_full_char_zero_positive_KVZ_actual_P_identity_mod_C3':openP,
 'fresh_Z_zero_true_ell_actions_actual_ten_necessities_P':ell,
 'fresh_Z_zero_all_three_C3_closed_field_actual_Q_P_source':Zfield,
 'fresh_Z_zero_full_char_zero_positive_actual_P_identity_mod_C3':ZP,
 'fresh_all_three_C3_V_zero_physically_empty':Vempty,
 'logical_bridge':'206wholefreshreplayof195actualH3andallsmallNec/P/Mpcworkingunits/M0ASunit/M-adicquadratics/scaling/LCfiniteboundary/monicframesmatchesgold;205wholefreshreplay196Zsource/204W0k8P/J4allclosedexclusion/ell0unit/linearNec/P/finiteboundarymatchesgold. NewopenproperVZunit:fiveactualM2Necindices1/11/2/5/6andtrueM/M2actionsreducedbyactualglobalmonicH3M3BEFOREunitnormalization=>15vectorsbasis(1,M,M2),actualPtargetunit. Physicalh=M/p,s=c/punitmaps/fullknownunitfactorizationsfresh. ClosedirreducC3all3roots:ALLsource/workingunitpolysreducedwithFULLminpolyquotientmultiplybacks;onlyoldASunitcontentsremovedandnonzeroκfieldscalarsnormalizedbyexplicitgcdinversemodC3. Fixed15QQ[p,s,k]weightsκdegree<3,FULLQQ[h,p,s,k]identitysumwiVi-D*T=C3*Q. D=p*s*Kbase*Vbase*ZoldworkingunitverifiedBEFOREclosedreduction,soD*TASunit/zeroLHScontradictionALL3closedκvalues. ProperZ0Vunit:retained204WASunitand205ell0unit,11ell-linearNec+actualP;lowfiveNec1/11/2/5/6withtrueellactionsreducedbyactualmonicell2beforeunitnormalize=>10vectorsbasis(1,ell),Punit. AllC3fieldquotients/scalarinversesnative;fixed10polynomialweights FULLsumwiVi-T=C3*Q=>all3closedZ0VunitASempty. OnC3,A_kappa=0andB_kappaunitbyexactclosedinverse,soV=A*r-B=-BunitforALLr:V0physicallyempty. ThusproperALLZcoveredopenVZandZ0Vunit. EndpointCuC3empty188andC0empty179retained=>ENTIREALLCA0C3ASempty. k2-1workingchartunit=>A_kappaASunitglobally;thisisnewglobalgate,notCu-onlyassumptiontransfer.',
 'retained_verification_scope':'Fresh206WHOLE/205WHOLEequalsgold;newactualM3/ell2actions+unitmaps+all3C3conjugates/allminpolyquotients/fieldscalarinverse/fullpositivepolynomialidentities/V0emptyALLchar0native. Old188CuC3empty/179C0emptyandoriginalphasebridges/ASunitnecessitybyfixedtheorems/allpinnedhashes,notoldwholeexecutions. OpenDixon924x1605rank777andZ0Dixon180x513rank174onlydiscovery;proofusesliteralweightsindependentfullpolynomialnative. qplusprofilesNOcandidateareNOTnonmembershiporASexclusion.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms/matrix2m. NewopenMactions198products/max3,13,9,33/27bits;unit scaling137/max3,11,8,28/25bits;C3fieldsource213/maxκ28/80bits. Openfixed15weights2091bits/actualproductsmaxκ12,p8,s12. Z0ellactions108/maxell2,p20,k38/40bits;closedfield140/maxκ30/96bits;Z0fixed10weights770bits/actualproductmaxκ4,p30. Noκpoleweights/noquotientringunitassumptionsunsupported/nocapextension.',
 'remaining':'ENTIREA0C3all3closedoriginalASemptyCOMPLETE;C3andA_kappaASunitglobalonworkingchart. qplusall2rootsproperopen/Z0/V0NOTexcludedbythiscertificate. ProperopenremainingAScurve/finite43770envelopeASrecognition/isomorphism/otherparents/Omega/boundaries/forms/globalAS4OPEN.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_ENTIRE_ALL_C_A0_C3_ALL_THREE_CLOSED_ORIGINAL_AS_EXCLUSION_GLOBAL_A_UNIT',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'entireALLCA0all3C3ASexclusionglobalAunit certificate mismatch'
