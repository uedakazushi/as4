#!/usr/bin/env python3
"""FullclosedH original+i quadraticparent recognition in constructedK4/Punit.

Uses164allclosedtopplane,thenactualP*two-conicpositiveidentities.
ConstructedASsufficiency/fullisomorphisms/Autare retained134theorems.
"""
import argparse,hashlib,json,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_after_threeL_plane_constructed_conic_targets import run as target_definition
from first_I_diagonal_H_plane_conic_integer_replay import run as positive
from first_I_diagonal_after_threeL_H_recognition_common_poles import run as common
PRIOR='certificates/first_I_diagonal_H_closed_original_AS_constructed_top_plane_recognition.json.gz'
TARGET='research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz'
CONSTRUCTED='certificates/first_I_diagonal_all_constructed_target_AS_iff_individual_Punit.json.gz'
CERT='certificates/first_I_diagonal_H_closed_quadratic_parent_original_AS_constructed_K4_all_closed.json.gz'
def compute():
 st=time.monotonic();prior=archive(PRIOR);fixed=archive(TARGET);constructed=archive(CONSTRUCTED)
 for obj in[prior,fixed,constructed]:
  for path,digest in obj['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
 target=target_definition();assert json.loads(json.dumps(clean(target)))==fixed['record'];proofs={};weights=[]
 for eps in[1,-1]:
  paths=[f'research_inputs/first_I_diagonal_H_plane_conic_eps{eps}_{variant}_integer_weights.json.gz'for variant in['forward','reverse']];weights+=paths;records=[]
  for path in paths:
   p=positive(path);assert p['all_two_times21_phase_both_field_coefficients_exact']and p['all_source_and_target_unit_divisions_exact'];p.pop('positive_weights');records.append(p);assert time.monotonic()-st<600
  poles=common(paths);G=tuple(fmpq_poly(list(map(fmpq,co)))for co in poles['actual_remaining_common_factor']);assert G==(fmpq_poly([1]),fmpq_poly([]));assert poles['actual_remaining_degree']==0
  proofs[str(eps)]={'fresh_two_full_native_P_times_conic_identities':records,'actual_baseunit_removal_and_coprimality':poles}
 pins=[PRIOR,TARGET,CONSTRUCTED,'certificates/first_I_diagonal_generic_original_exhaustion.json.gz','code/first_I_diagonal_after_threeL_plane_constructed_conic_targets.py','code/first_I_diagonal_H_plane_conic_rational_matrix.py','code/first_I_diagonal_H_plane_conic_integer_replay.py','code/first_I_diagonal_after_threeL_H_recognition_common_poles.py','code/first_I_diagonal_after_threeL_H_closed_rational_matrix.py','code/first_I_diagonal_quadratic_parent_closed_field_unit_gcd.py']+weights
 out={'status':'ALL_CLOSED_H_ORIGINAL_PLUS_I_QUADRATIC_PARENT_AS_RECOGNIZED_IN_CONSTRUCTED_K4_PUNIT_COMPLETE','scope':'Characteristic0 algebraicallyclosed;originalfirstI diagonal mainPunitAS,n!=-1,0,3,regularu,Nakayamascalar+i,intrinsicratio+i,quadraticparenth2-(n-1)h+1=0,and6t2=25. ALLclosedoriginalASareexactlytheindividualPunitgeometricpointsofphysicalh polefreeconstructedtwo-conicK4fiber. Bothhpositions,n1,bothK_Hembeddingsandbothybranchesincluded. NoThreeL/constructedmembershipassumption. AllareKoszulAS4 withHilbert(1-z)^-4. RetainedfullconstructedgradedisotestG(r),Japplies;AutGm,no nonidentityunipotents.','fresh_exact_original_coordinate_conic_targets':target,'fresh_both_y_branches_all_closed_conic_necessity':proofs,'original_top_plane_all_closed_dependency':PRIOR,'constructed_individual_Punit_AS_sufficiency_and_full_groups_dependency':CONSTRUCTED,'all_closed_logic':'164placeseveryoriginalASinthephysicalh constructedtopplane. Source163identitytopcoordinatesS=top4,F=top5,U=t*top5-top6identifythetwo135polefreeconicconditions;onlyexplicitstructuralunitDcleared. Onthisplane,actualoriginal15Q(y)andSchurPf restrictedto3phasesareexactlythenecessarysourcegenerators;onlyprovedr-baseunitdivisors/nonzeronumberfieldconstantsremoved. FourfullnativeK_H[r]identitiesq_j*P*conic_a=sum(polynomialweights*necessarysource)verifiedforall21degree5phasecoefficientsandbothKfieldcomponents. Actualr-baseunitdivisionsleavecoprimeq1/q2,provedbyexactpolynomialdivisionsanddegree-preservingmodularBezout1;noadditionalclosedrpoleremains. OriginalPunitforcesbothconicszeroALLclosed. Planeembeddingand135flat4fiberidentifytheoriginaltopwithK4geometricpoint. Converse/allclosedsufficiency/Koszul/fullgroupsare134existingtheorems,withtheirinputhashesretained. Noconstructionfiberreducednessassumptionandnoextra globaldomain/noetherian/PBWassumption.','remaining':'Generalother scalarcoefficientsquadraticparentrecognition,rationalparentrecognition,otherintrinsicratios/closedparentcomplement,unconstructedPzero,otherformsandglobalAS4remainOPEN. This completes onlythedeclaredclosedH,+i quadraticparentbranch.','resource_controls':'Allnewnativeproofstagesretain1mproducts,100sourceparameterdegree/24000integerencodeddegree,40000bit/100kterms,eachmatrix2mcells,120smeaningfulstage/600scombined/2GiB. Finiteprofilesandconstantmatrixsolvesdiscoverweights;allphaseandfieldcoefficientsaretheproof.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 assert time.monotonic()-st<600;print('PASS_H_CLOSED_ORIGINAL_QUADRATIC_PARENT_FULL_K4_RECOGNITION','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'HclosedK4recognitioncertificate mismatch'
