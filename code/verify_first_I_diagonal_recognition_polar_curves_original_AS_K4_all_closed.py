#!/usr/bin/env python3
"""Full ALLclosed original+i K4 recognition on PHYSICAL r1/rs1 branches.
Do not claim bothquadraticparents over an entire n/t coefficientline.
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
from verify_first_I_diagonal_adapted_five_Q15_real_component_necessity import compute as Jnecessity
from first_I_diagonal_after_threeL_plane_constructed_conic_targets import run as target_definition
from first_I_diagonal_recognition_polar_curve_integer_replay import run as plane
from first_I_diagonal_recognition_polar_curve_conic_integer_replay import run as conic
from first_I_diagonal_recognition_polar_curve_common_poles import run as common
SOURCE='research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz'
JREAL='certificates/first_I_diagonal_adapted_five_original_Q15_J_closed_real_components_necessary_all_closed.json.gz'
TARGET='research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz'
CONSTRUCTED='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz'
PRIOR='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'
CERT='certificates/first_I_diagonal_recognition_polar_curves_original_AS_constructed_K4_all_closed.json.gz'
def canonical(value):return json.loads(json.dumps(clean(value)))
def compute():
 st=time.monotonic();source=archive(SOURCE);targetfixed=archive(TARGET)
 for obj in[source,targetfixed,archive(PRIOR),archive(JREAL),archive(CONSTRUCTED)]:
  for path,digest in obj['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
 q=originalQ();u=realunits();c=coverunits();f=actualPf();assert canonical(c)==source['records']['verified_cover_unit_primitive']and canonical(f)==source['records']['verified_Pf15_P'];j=Jnecessity();assert j==archive(JREAL);target=target_definition();assert canonical(target)==targetfixed['record'];results={};weights=[]
 def coprime(paths):
  p=common(paths);assert fmpq_poly(list(map(fmpq,p['actual_remaining_common_factor']))).degree()==0 and p['actual_remaining_degree']==0;return p
 for physical in['r1','rs1']:
  paths=[f'research_inputs/first_I_diagonal_recognition_polar_curve_{physical}_{v}_integer_weights.json.gz'for v in['forward','reverse']];weights+=paths;positive=[]
  for path in paths:
   a=plane(path);assert a['all_two_times126_phase_and_all_s_coefficients_exact'];a.pop('positive_weights');positive.append(a)
  polar=coprime(paths);conics={}
  for component in[0,1]:
   paths=[f'research_inputs/first_I_diagonal_recognition_polar_curve_{physical}_conic_component{component}_{v}_integer_weights.json.gz'for v in['forward','reverse']];weights+=paths;records=[]
   for path in paths:
    a=conic(path);assert a['all_two_times21_phase_and_all_s_coefficients_exact'];a.pop('positive_weights');records.append(a)
   conics[str(component)]={'actual_real_y_component':component,'fresh_two_full_native_P_conic_identities':records,'all_closed_coprimality':coprime(paths)}
  results[physical]={'fresh_two_full_native_betaP_ell_m_identities':positive,'all_closed_plane_coprimality':polar,'fresh_conic_real_and_y_components':conics};assert time.monotonic()-st<600
 helpers=['code/first_I_diagonal_recognition_polar_curve_beta_matrix.py','code/first_I_diagonal_recognition_polar_curve_integer_replay.py','code/first_I_diagonal_recognition_polar_curve_conic_matrix.py','code/first_I_diagonal_recognition_polar_curve_conic_integer_replay.py','code/first_I_diagonal_recognition_polar_curve_common_poles.py','code/first_I_diagonal_after_threeL_original15Q_adapted_source.py','code/first_I_diagonal_after_threeL_original15Q_unit_primitive.py','code/first_I_diagonal_after_threeL_originalQ_cover_unit_primitive.py','code/first_I_diagonal_after_threeL_adapted_Pf15_P_source.py','code/first_I_diagonal_after_threeL_plane_constructed_conic_targets.py','code/verify_first_I_diagonal_adapted_five_Q15_real_component_necessity.py'];pins=[SOURCE,JREAL,TARGET,PRIOR,CONSTRUCTED]+helpers+weights
 out={'status':'ALL_CLOSED_ORIGINAL_AS_IFF_CONSTRUCTED_K4_PUNIT_ON_PHYSICAL_R1_OR_RS1_POLAR_BRANCHES_COMPLETE','scope':'Characteristic0 algebraicallyclosed,originalfirstI diagonal mainPunitAS,n!=-1,0,3,regularu,Nakayamascalar+i,intrinsicratio+i,quadraticparentandPHYSICAL r=1 orr*s=1. EVERYregularclosedpointofthesetwoMARKEDcurvesrecognizedinphysicalh K4individualPunit;converseAS/Koszul/fullG(rho),J/AutGm retained134. Bothysigns andallclosedscalar intersections included. This isNOTa claimcoveringbothquadraticparentsoverentireunmarkedn/tlines;physicalr=-1andrs=-1areNOTimplicitlyincluded.','fresh_original_source_replays':{'originalQ_products':q['native_products'],'actual_realunit_contents':u['actual_contents'],'coverunit_products':c['native_products'],'actual_Pf_P_products':f['native_integer_polynomial_products'],'both_full_source_records_matched':True},'fresh_global_J_real_component_necessity':j,'fresh_exact_actual_original_coordinate_conic_targets':target,'fresh_two_physical_curves_full_recognition':results,'all_closed_logical_bridge':'OriginalThreeL162placesASinconstantdet48five-source163. GlobalpositiveJclosure165justifiesALL30realQ. Onr1/rs1substitutionclearsONLYpowerofs. Exactcommonworkingunitdivisions useonlys,s+-1,and(s+3 forr1,3s+1 forrs1);allareoriginalbaseunitsafterphysicalsubstitution. Actualbeta=(D/s)*Hinvrow4*xi up toretainedknownoriginalpairingunit;eachremovedcontent/nonzerorationalunittracked. ThusoriginalAS P/beta nonzero. Fresh4positive126phaseidentities Q_s*beta*P*ell/m innecessaryQ/Pf ideal,withactualcommonworkingunitremoval+exactdivisions+degreepreservingmodularBezout1,forceplaneALLclosed. Fresh8positive21phaseidentities forP*actualtwo-conic REAL/ycomponents,eachpaircoprimeafteronlyworkingunits,forcebothconicsALLclosedandbothysigns. PolefreeplaneembeddingidentifiesK4;retained134providesconverse/Koszul/fullgroups. Noextra scalarclosedhole,noglobaldomain/noetherian/PBWassumption.','remaining':'Generalquadraticparent recognitionawaythesetwoPHYSICALcurvesandcompletedH/q0closedfields,rationalparentrecognition,otherintrinsicratios,unconstructedPzero,otherforms/globalAS4 OPEN. Negativephysicalcurvesnotcoveredbyunprovedsignsymmetry.','resource_controls':'Allnativeproofstages1mproducts/40000bit/100kterms;source100degree orinteger24000degree;matrix2mcells/120smeaningfulstage/600scombined/2GiB. Discovery modularprofilesnotproof;FULLphaseintegerpolynomialidentitiesareproof.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS_POLAR_CURVES_ALL_CLOSED_ORIGINAL_AS_FULL_K4_RECOGNITION','seconds',time.monotonic()-st,flush=True);return canonical(out)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'polarcurveoriginalASfullK4certificate mismatch'
