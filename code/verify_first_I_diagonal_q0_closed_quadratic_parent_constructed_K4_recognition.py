#!/usr/bin/env python3
"""Allclosed t^2=2 original+i quadraticparent FULL K4/Punit recognition.
Fresh original sources, positiveJ closure, plane and conic identities,
all actual closed polar points. Both y signs via30realQ necessity.
"""
import argparse,hashlib,json,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_after_threeL_original15Q_adapted_source import run as originalQ
from first_I_diagonal_after_threeL_original15Q_unit_primitive import run as realunits
from first_I_diagonal_after_threeL_originalQ_cover_unit_primitive import run as coverunits
from first_I_diagonal_after_threeL_adapted_Pf15_P_source import run as actualPf
from verify_first_I_diagonal_adapted_five_Q15_real_component_necessity import compute as J_necessity
from first_I_diagonal_after_threeL_plane_constructed_conic_targets import run as target_definition
from first_I_diagonal_q0_real_Q_recognition_integer_replay import run as plane
from first_I_diagonal_q0_real_Q_recognition_common_poles import run as common
from first_I_diagonal_q0_real_Q_closed_point_beta_positive import run as point
from first_I_diagonal_q0_real_Q_plane_conic_integer_replay import run as conic
from first_I_diagonal_quadratic_parent_closed_field_unit_gcd import Field
SOURCE='research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz'
JREAL='certificates/first_I_diagonal_adapted_five_original_Q15_J_closed_real_components_necessary_all_closed.json.gz'
TARGET='research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz'
CONSTRUCTED='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz'
PRIOR='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'
CERT='certificates/first_I_diagonal_q0_closed_quadratic_parent_original_AS_constructed_K4_all_closed.json.gz'
def canonical(value):return json.loads(json.dumps(clean(value)))
def compute():
 st=time.monotonic();source=archive(SOURCE);fixedtarget=archive(TARGET)
 for obj in[source,fixedtarget,archive(CONSTRUCTED),archive(PRIOR),archive(JREAL)]:
  for p,h in obj['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 q=originalQ();u=realunits();c=coverunits();f=actualPf();assert canonical(c)==source['records']['verified_cover_unit_primitive']and canonical(f)==source['records']['verified_Pf15_P'];j=J_necessity();assert j==archive(JREAL);target=target_definition();assert canonical(target)==fixedtarget['record'];assert time.monotonic()-st<600
 paths=[f'research_inputs/first_I_diagonal_q0_real_Q_recognition_{v}_integer_weights.json.gz'for v in['forward','reverse']];weightinputs=paths[:];positive=[]
 for path in paths:
  result=plane(path);assert result['all_two_times70_phase_both_field_coefficients_exact'];result.pop('positive_weights');positive.append(result)
 poles=common(paths);G=tuple(fmpq_poly(list(map(fmpq,co)))for co in poles['actual_remaining_common_factor']);expected=(fmpq_poly([-6,5,1]),fmpq_poly([-1,1]));FF=Field(6);assert FF.mul((fmpq_poly([-1,1]),fmpq_poly([])),(fmpq_poly([6,1]),fmpq_poly([1])))==expected;assert G==expected and poles['actual_remaining_degree']==2
 points=[]
 for label in['r1','rs1']:
  result=point(0,label);assert result['all_two_times126_phase_both_field_coefficients_exact'];points.append(result);assert time.monotonic()-st<600
 conics={}
 for component in[0,1]:
  paths=[f'research_inputs/first_I_diagonal_q0_plane_conic_component{component}_{v}_integer_weights.json.gz'for v in['forward','reverse']];weightinputs+=paths;records=[]
  for path in paths:
   result=conic(path);assert result['all_two_times21_phase_both_field_coefficients_exact']and result['all_source_and_target_unit_divisions_exact'];result.pop('positive_weights');records.append(result)
  polar=common(paths);G=tuple(fmpq_poly(list(map(fmpq,co)))for co in polar['actual_remaining_common_factor']);assert G==(fmpq_poly([1]),fmpq_poly([]))and polar['actual_remaining_degree']==0;conics[str(component)]={'actual_real_y_component_index':component,'fresh_two_positive_identities':records,'exact_coprimality_after_only_baseunit_divisions':polar};assert time.monotonic()-st<600
 helpers=['code/first_I_diagonal_q0_closed_real_Q_recognition_matrix.py','code/first_I_diagonal_q0_real_Q_recognition_integer_replay.py','code/first_I_diagonal_q0_real_Q_recognition_common_poles.py','code/first_I_diagonal_q0_real_Q_closed_point_beta_positive.py','code/first_I_diagonal_q0_real_Q_plane_conic_matrix.py','code/first_I_diagonal_q0_real_Q_plane_conic_integer_replay.py','code/first_I_diagonal_quadratic_parent_closed_field_unit_gcd.py','code/first_I_diagonal_after_threeL_original15Q_adapted_source.py','code/first_I_diagonal_after_threeL_original15Q_unit_primitive.py','code/first_I_diagonal_after_threeL_originalQ_cover_unit_primitive.py','code/first_I_diagonal_after_threeL_adapted_Pf15_P_source.py','code/first_I_diagonal_after_threeL_plane_constructed_conic_targets.py','code/verify_first_I_diagonal_adapted_five_Q15_real_component_necessity.py'];pins=[SOURCE,JREAL,TARGET,CONSTRUCTED,PRIOR]+helpers+weightinputs
 out={'status':'ALL_CLOSED_T2_2_ORIGINAL_PLUS_I_QUADRATIC_PARENT_AS_IFF_CONSTRUCTED_K4_INDIVIDUAL_PUNIT_COMPLETE','scope':'Characteristic0 algebraicallyclosed;originalfirstI diagonal mainPunitAS,n!=-1,0,3,regularu,Nakayamascalar+i,intrinsicratio+i,quadraticparenth2-(n-1)h+1=0,t2=2. OriginalAS exactly individualPunit geometricpoints of physicalh polefreeconstructed K4 atEVERYclosedcoefficient,includingn1,bothhpositions,bothK0embeddingsandBOTHybranches. AllKoszul;retained134fullgradedisotestG(rho),J/AutGm/no nonidentityunipotents applies. No reducedness assumption.','fresh_original_source_replay':{'actual_originalQ_native_products':q['native_products'],'real_unit_contents':u['actual_contents'],'cover_unit_native_products':c['native_products'],'actual_Pf_P_native_products':f['native_integer_polynomial_products'],'both_fixed_source_records_matched_completely':True},'fresh_global_actual_J_real_component_necessity':j,'fresh_exact_original_coordinate_conic_targets':target,'fresh_two_positive_plane_identities':positive,'actual_common_plane_polar_factor':poles,'fresh_two_actual_beta_closed_point_identities':points,'fresh_conic_real_and_y_components_all_closed':conics,'all_closed_logical_bridge':'OriginalThreeL162andunitdet48five-source163applyALLclosed. PositiveoriginalJclosure165 gives ALL30 realQcomponents necessary,so reductionoverK0=QQ[s]/(s2+6s+1) retainsBOTH ysignswithoutquarticfieldpoint-assumptions. NativeP*ell/m identitiesusingactual30Q/Pf give planeawaytheirQmultipliers. ExactbaseunitdivisionanddegreepreservingmodularBezout removeeverycommonfactor except(r-1)(r+s+6)=(r-1)(r-s^-1). Atbothpointsactualbeta=(D/s)*Hinvrow4andPnonzeroforceell=m0viaall126phaseidentities. Thenonplaneactualconictargets953productsarepolynomialpairsA+yB. ForEACHreal/ycomponentandEACHconic,twonativepositiveidentitiesP*component=necessarysourceweights havecoprimemultipliersafteronlybaseunitdivisions. ThusbothcomponentsvanishALLclosedandhencebothactualconicsvanishforBOTHysigns. PolefreeplaneembeddingidentifiesK4;converse/Koszul/fullisomorphisms/Aut areexistingallclosed134theorems. No n1 exclusion/noextra domain/noetherian/PBWassumption.','remaining':'Generalother scalarquadraticparentrecognition,rationalparentrecognition,otherintrinsicratios,unconstructedPzero,otherforms/globalAS4 OPEN. ClosedHbranchalreadycomplete165andclosedq0branchcompletehere;do notreopen either.','resource_controls':'Eachnativeproofstage <=1mproducts/40000bit/100kterms/100sourceparameterdegree or24000integerdegree;eachmatrix2mcells/120smeaningfulstage/600scombined/2GiB. General987QQ(s)512pointreconstructionfailure preservedasWIP,not proof,cap notraised.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS_Q0_CLOSED_ORIGINAL_QUADRATIC_PARENT_FULL_K4_RECOGNITION','seconds',time.monotonic()-st,flush=True);return canonical(out)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'q0closedK4recognitioncertificate mismatch'
