#!/usr/bin/env python3
"""Exclude both closed qplus roots on the entire original A0 AS parent."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_C3_global_AS_exclusion import compute as compute207,CERT as BASE207
from verify_first_I_diagonal_A_zero_V_zero_M_centered_finite_AS import compute as compute200,CERT as BASE200
from first_I_diagonal_A_zero_C3_global_unit_positive_P import closed_field_source
from first_I_diagonal_A_zero_qplus_global_unit_positive_P import INPUT,positive_qplus,V_zero_qplus_eta
CUQP='certificates/first_I_diagonal_C_equals_u_k_square_plus_two_k_minus_one_zero_original_AS_exclusion_all_closed.json.gz'
C0='certificates/first_I_diagonal_C_zero_all_other_intrinsic_ratios_original_AS_exclusion_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_qplus_zero_entire_all_C_original_AS_exclusion_all_closed_positive_P_and_V_zero_eta_global_unit.json.gz'
HELPERS=['first_I_diagonal_A_zero_qplus_global_unit_positive_P','first_I_diagonal_A_zero_C3_global_unit_positive_P','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));previous=compute207();assert previous==archive(BASE207),'fresh207C3globalgate/openM3/Zell2modules mismatch';old200=compute200();assert old200==archive(BASE200),'fresh200V0positivec/M/etaactualsource mismatch'
 for path in [CUQP,C0]:
  for p,h in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 fixed=archive(INPUT);S=previous['fresh_open_physical_h_p_s_unit_scaling'];O=closed_field_source(S,'qplus');assert [r['owner']for r in previous['fresh_open_true_M_M2_actions_actual_fifteen_necessities_P']['records'][:-1]]==fixed['open']['source_owners'];OP=positive_qplus(O,fixed['open'],S['working_unit_texts'],'open_ALL')
 ell=previous['fresh_Z_zero_true_ell_actions_actual_ten_necessities_P'];Z=closed_field_source(ell,'qplus');assert [r['owner']for r in ell['actual_module_records'][:-1]]==fixed['Z_zero']['source_owners'];ZP=positive_qplus(Z,fixed['Z_zero'],ell['working_unit_texts'],'Z_zero_one');V=V_zero_qplus_eta(old200['fresh_rational_c_m_AS_maps_and_unexpanded_eta_nonzero_degree_bound']);assert V['status']=='ALL_BOTH_QPLUS_CLOSED_PROPER_V_ZERO_ORIGINAL_AS_EXCLUDED'
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE207,BASE200,CUQP,C0,INPUT,'code/verify_first_I_diagonal_A_zero_C3_global_AS_exclusion.py','code/verify_first_I_diagonal_A_zero_V_zero_M_centered_finite_AS.py']+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ENTIRE_A_ZERO_ALL_C_ALL_BOTH_CLOSED_QPLUS_ROOTS_ORIGINAL_AS_EXCLUDED_AND_GLOBAL_QPLUS_AS_UNIT_COMPLETE',
 'scope':'FirstIdiagonaloriginalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,ALLC,ALLclosedphysicalcoefficients/bothuroots/negativeNak. qplus=k2+2k-1=0hasNOoriginalASatBOTHconjugateroots. qplusisASunitTHROUGHOUTentireworkingA0parent,notonlyCu. Retained207C3/A_kappaunitsalsoglobal. NoASclassificationcompletionclaim.',
 'fresh207_full_global_C3_gate_and_actual_open_M3_closed_Z_ell2_sources_sha256':hashlib.sha256(json.dumps(previous,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh200_full_V_zero_positive_M_centered_actual_source_rational_maps_and_finite_eta_sha256':hashlib.sha256(json.dumps(old200,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
 'fresh_open_all_both_qplus_closed_field_actual_Q_P_source':O,
 'fresh_open_full_char_zero_positive_all_workingunit_actual_P_identity_mod_qplus':OP,
 'fresh_Z_zero_all_both_qplus_closed_field_actual_Q_P_source':Z,
 'fresh_Z_zero_full_char_zero_positive_actual_P_identity_mod_qplus':ZP,
 'fresh_V_zero_all_both_qplus_unique_rational_maps_and_unit_necessary_residual':V,
 'logical_bridge':'Fresh207WHOLEincludes206M0ASunit/actualmonicH3M3/M-adicquadratics/trueM/M2actions/physicalh=M/p,s=c/p/15vectors/P,205wholeincludes204WASunit/actualell2/ell0ASunit/trueellactions10vectors/P. Allqplusirreduc2closedfieldsourceandoldworkingunitimageswithFULLminpolyquotients;onlyoldASunitcontentsremovedandκfieldscalarinverseschecked. OpenproperVZunitfixed15QQ[p,s,k]weightsκdegree<2FULLQQ[h,p,s,k]sumwiVi-Dall*T=qplus*Q,whereDall=p*s*(s-1)*(s+1)*(p*s-1)*(p+1)*Kbase*Vbase*ZoldworkingunitverifiedBEFOREclosedreduction. AtbothrootsDall*TASunitcontradictsnecessaryzero. SmallerKVZtarget/noneNOcandidateswerenotproof;fullactualunitproductissuccessfulcertificate. ClosedZ0Vunitfixed10QQ[p,k]weightsFULLsumwiVi-T=qplus*Q=>bothclosedASempty. ClosedproperV0:newfull200freshreplayfixespositivec-linearR,m-c-bilinearH,andactualbaseNecQ0M2. Oldrationalc/Mmapsreducedmodqpluswithallrawnumerator/denominatorquotientmultiplybacks/fieldinverses;R1andH_M(c)fieldunitsverifiedandR(c)=H(m,c)=0,soALLAScandidatesuniquelyc=(-223268k+99882)/782383,m=(-93681901976k+38846976500)/9239160847. ActualbaseNecQ0value=((-11502095377841462615692915554615296)k+4764323901211644936849347561488384)/194710934490518824649929,nonzerofieldunitwithnativeinverse=>AScontradictionBOTHconjugates. Noexpandedeta242/noκpointsample. ProperopenVZ/Z0Vunit/V0coverALLproper. RetainedCuqplusempty189/C0empty179glueALLC,negativeNakGaussianconjugation/bothuroots. qplusglobalASunitderivedhere,notCu-onlygatetransferred.',
 'retained_verification_scope':'Fresh207WHOLEand200WHOLEequalsfixedgold;newall2closedqplusquotient/scalarinverse/positiveopenfullunitP/positiveZ0P/V0rationaluniqueness+actualnonzerobaseNecinverseallchar0native. Old189Cuqplusempty/179C0emptybyfixedtheorems/allpinnedhashes,notoldwholeexecutions. OpenDixon616x1036rank520/Z0Dixon120x350rank116discoveryseparatefromindependentfullpolynomialliteralweightsreplay.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachactualparameterdegree100/40000bits/100kterms/matrix2m. Closedopenfield216products/maxh,p,s,k2,5,8,28/62bits;Z0field167/maxell1,p16,k30/68bits. Open15weights1175bits/fullpositivepolynomialmaxk11,p8,s12;Z0tenweights439bits/maxk2,p30. V0allrawrationalmapquotients/fieldgcdinverses/necessityHorner112products/maxk62/2596bits. eta242notexpanded/noresourcecapbypass.',
 'remaining':'ENTIREA0qplusall2closedoriginalASemptyCOMPLETE,qplusASunitGLOBALonworkingparent;207C3/A_kappaunitsretained. RemainingproperAScurve/finite43770envelopeASrecognition/exclusion/isomorphism/otherparents/Omega/boundaries/forms/globalAS4OPEN.',
 'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 print('PASS_ENTIRE_ALL_C_A0_QPLUS_ALL_BOTH_CLOSED_ORIGINAL_AS_EXCLUSION_GLOBAL_UNIT',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'entireALLCA0all2qplusASexclusionglobalunit certificate mismatch'
