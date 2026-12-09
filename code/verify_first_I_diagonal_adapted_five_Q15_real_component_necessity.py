#!/usr/bin/env python3
"""All-closed actualJ closure justifies Q15 BOTHrealcomponentsafterThreeL.

No unsupported projection of a single algebraic extension equation.
"""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_adapted_five_J_intertwining import run as intertwining
from first_I_diagonal_original_Q_reflection_closure import run as reflection
PRIOR='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'
SOURCE='research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz'
VERIFIED='certificates/first_I_diagonal_H_closed_original_AS_constructed_top_plane_recognition.json.gz'
CERT='certificates/first_I_diagonal_adapted_five_original_Q15_J_closed_real_components_necessary_all_closed.json.gz'
def compute():
 st=time.monotonic()
 for obj in[archive(PRIOR),archive(SOURCE),archive(VERIFIED)]:
  for p,h in obj['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 j=intertwining();q=reflection();assert j['all144_J_involution_and120_intertwining_coefficients_exact']and q['all1170_original_coefficient_identities_exact_zero'];assert all(not c['imag']and c['den']and all(not any(m)for m,v in c['den'])for row in q['original_JQ_to_original_Q_transform']for c in row)
 pins=[PRIOR,SOURCE,VERIFIED,'code/first_I_diagonal_adapted_five_J_intertwining.py','code/first_I_diagonal_original_Q_reflection_closure.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'];out={'status':'ALL_CLOSED_ORIGINAL_PLUS_I_QUADRATIC_PARENT_AFTER_THREEL_Q15_BOTH_REAL_COMPONENTS_NECESSARY_COMPLETE','fresh_actual_J_original_top_intertwining':j,'fresh_all1170_positive_originalQ_J_closure':q,'actual_Q_J_transform_denominator_parameter_degree_zero':True,'scope':'OriginalfirstI diagonal mainPunitAS,n!=-1,0,3,regularu,Nakayamascalar+i,intrinsicratio+i,quadraticparent;afterprovedThreeLglobalfive-source. ALL30QQ[r,s]realcomponentquadricsintheverifiedcover-unitprimitivefixedinputarenecessaryatEVERYclosedcoefficient,includingn1. Noadditionalminor/specialscalar exclusion.','source_component_record':SOURCE,'logical_positive_bridge':'ActualtopmapTT(y)intertwinesJ:TT(-y)=J_top TT(y),fivephasesfixed. OriginalQ15polynomialpositiveclosureQ(Jtopv)=M(n,t)Q(v)hasconstantparameterdenominatorandall1170coefficientschecked. ThusoriginalASQ(TT(y)xi)=0impliesQ(TT(-y)xi)=0onALLclosedbase. KnownrealandcovercommonfactorremovalsU_i(y)haveonlybaseunitnorms;theunitremovalidentitiesintheverifiedsourcegivetheprimitiveQ_i(y)=Q_i(-y)=0. Since2andyareunits,theactualeven=(Qplus+Qminus)/2andodd=(Qplus-Qminus)/(2y)coefficientsbothvanish. ThisusespositiveJclosure,notunjustifiedcomponentwisevanishing.','remaining':'QQ(r,s)coefficientframerank6hasadditionalpolesandisnotautomaticallyglobalbasis. ActualglobalPf/Q=>twoadaptedrecognitioncoordinateszeroawaytheHcompletedbranchisOPEN. Otherintrinsicratios/globalAS4remainOPEN.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS_ALL_CLOSED_ACTUAL_Q15_REAL_COMPONENT_NECESSITY','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'actualJrealcomponentnecessitycertificate mismatch'
