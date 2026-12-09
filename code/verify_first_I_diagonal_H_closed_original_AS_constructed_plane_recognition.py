#!/usr/bin/env python3
"""All-closed originalAS recognition of the constructed TOPPLANE on6t2=25.

This does not yet assert membership in the constructedtwo-conicK4fiber.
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
from first_I_diagonal_after_threeL_H_recognition_integer_replay import run as replay
from first_I_diagonal_after_threeL_H_recognition_common_poles import run as common
from first_I_diagonal_after_threeL_H_closed_point_beta_positive import run as point
from first_I_diagonal_quadratic_parent_closed_field_unit_gcd import Field
PRIOR='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'
INPUT='research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz'
CERT='certificates/first_I_diagonal_H_closed_original_AS_constructed_top_plane_recognition.json.gz'
def compute():
 st=time.monotonic();prior=archive(PRIOR);fixed=archive(INPUT)
 for record in[prior,fixed]:
  for path,digest in record['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
 q=originalQ();u=realunits();c=coverunits();f=actualPf();assert clean(c)==fixed['records']['verified_cover_unit_primitive'];assert clean(f)==fixed['records']['verified_Pf15_P'];assert c['all_polynomial_divisions_and_original_reconstructions_exact'];assert time.monotonic()-st<600
 results={};weightinputs=[];FF=Field(-98);expected=(fmpq_poly([98,-99,1]),fmpq_poly([-1,1]));assert FF.mul((fmpq_poly([-1,1]),fmpq_poly([])),(fmpq_poly([-98,1]),fmpq_poly([1])))==expected
 for eps in[1,-1]:
  paths=[f'research_inputs/first_I_diagonal_after_threeL_H_recognition_eps{eps}_{var}_integer_weights.json.gz'for var in['forward','reverse']];weightinputs+=paths;positive=[]
  for path in paths:
   result=replay(path);assert result['all_two_times70_phase_both_field_coefficients_exact'];result.pop('positive_weights');positive.append(result);assert time.monotonic()-st<600
  polar=common(paths);G=tuple(fmpq_poly(list(map(fmpq,co)))for co in polar['actual_remaining_common_factor']);assert G==expected;closed=[]
  for label in['r1','rs1']:
   result=point(eps,label);assert result['all_two_times126_phase_both_field_coefficients_exact'];closed.append(result);assert time.monotonic()-st<600
  results[str(eps)]={'fresh_two_full_native_positive_identities':positive,'actual_exact_common_factor_and_nonzero_resultant':polar,'fresh_two_closed_point_actual_beta_identities':closed}
 helpers=['code/first_I_diagonal_after_threeL_original15Q_adapted_source.py','code/first_I_diagonal_after_threeL_original15Q_unit_primitive.py','code/first_I_diagonal_after_threeL_originalQ_cover_unit_primitive.py','code/first_I_diagonal_after_threeL_adapted_Pf15_P_source.py','code/first_I_diagonal_after_threeL_H_closed_rational_matrix.py','code/first_I_diagonal_after_threeL_H_recognition_integer_replay.py','code/first_I_diagonal_after_threeL_H_recognition_common_poles.py','code/first_I_diagonal_after_threeL_H_closed_point_beta_positive.py','code/first_I_diagonal_quadratic_parent_closed_field_unit_gcd.py'];pins=[PRIOR,INPUT,'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json']+helpers+weightinputs
 out={'status':'ORIGINAL_PLUS_I_QUADRATIC_PARENT_AS_CONSTRUCTED_TOP_PLANE_RECOGNITION_AT_ALL_CLOSED_COEFFICIENTS_6T2_25_COMPLETE','scope':'Characteristic0 algebraicallyclosed,originalfirstI diagonal mainPunitAS,n!=-1,0,3,regularu,Nakayamascalar+i,intrinsicratio+i,quadraticparent,and6t2=25. Originaltop liesin physicalh polefreeconstructedrank3planeatEVERYclosedn/u/h. Bothquadraticparentpositions,bothK_Hembeddingsandbothybranchescovered. NoThreeL/constructedmembershipassumption. N1isnotremovedasifThreeLprovedrecognition.','fresh_actual_source_replays':{'original15Q_products':q['native_products'],'original15Q_parameter_degree':q['native_max_degree'],'source_real_unit_contents':u['actual_contents'],'cover_unit_divisions':c['actual_removed_common_cover_unit_powers'],'cover_unit_products':c['native_products'],'actual_Schur_Pf_products':f['native_integer_polynomial_products'],'actual_Pf_source_row_unit_ledger':f['actual_diagonal_row_unit_weights'],'actual_Pf_stride':f['injective_parameter_encoding_stride'],'actual_Pf_source_support_bounds':f['verified_parameter_support_bounds'],'both_fixed_source_records_matched_in_their_entirety':True},'fresh_both_y_branch_closed_recognition':results,'actual_common_polar_factor':'(r-1)*(r+s-98)=(r-1)*(r-s^(-1))overH','logical_bridge':'Prior162originalThreeLnecessityputsALLoriginalASintoglobalfive-source163. Unitdet48adaptedcoordinateshaveconstructedtopplaneiffell=mzero. Actualoriginal15Q(y)andactualSchurPf vanish;neverseparatearbitraryycoefficientequations. FourfreshK_H[r]positiveQ*P*ell/midentitiesverifiedforall70phase/BOTHfieldcoefficients givevanishingawaytheirQs. Exactactualbaseunitdivisionsanddegree-preservingmodularpolynomialBezoutquotients proveonlyr1/rs1commonpoles. N1unitr2s+1wasNOTstripped. Atspecialr1/rs1,freshfull126phaseidentitiesusingtheACTUALnilbeta(D/s timesHinvrow4,notlastadaptedphase)givebeta*P*ell/m innecessaryideal. ActualAS P/beta unitsforceell=mzeroeverywhere. Both epsilon cases checked independently,withoutassumingJactiononnewcoordinateweights.','remaining':'Inside-plane necessity of the two polefreeconstructedconics/K4membershipisOPEN. Generalother scalarcoefficients/rationalparentrecognition,otherintrinsicratios,unconstructedPzero,otherforms/globalAS4remainOPEN. ThisisallclosedTOPPLANErecognitionon6t2=25,notcompleteK12recognition.','resource_controls':'Eachnativeidentity<=1mproducts/24000encodeddegree(or100sourceparameterdegree)/40000bit/100kterms,eachmatrix<=2mcells,120spermeaningfulstage/600scombined/2GiB. BackendQQmatrixsolvesonlydiscoverconstantweights;allphasefieldcoefficientsreplayednatively. Historical120sstops/finiteCRTdiscoveryareseparate,notPASS.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 assert time.monotonic()-st<600;print('PASS_H_CLOSED_ALL_ORIGINAL_AS_CONSTRUCTED_TOP_PLANE_RECOGNITION','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'HclosedoriginalASconstructedtopplanecertificate mismatch'
