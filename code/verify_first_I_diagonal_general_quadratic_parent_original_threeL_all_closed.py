#!/usr/bin/env python3
"""Complete original ThreeL necessity for all+i parent positions/all closed coefficients."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_quadratic_parent_closed_field_integer_replay import run as replay,SOURCE
from first_I_diagonal_quadratic_parent_closed_field_unit_gcd import run as poles
from first_I_diagonal_quadratic_parent_closed_rs_one_positive import run as closed
PRIOR='certificates/first_I_diagonal_general_quadratic_parent_original_threeL_away_two_scalar_fields.json.gz'
N1='certificates/first_I_diagonal_n1_plus_i_original_threeL_all_closed_three_parents.json.gz'
LINEAR='certificates/first_I_diagonal_general_linear_parent_original_threeL_all_closed.json.gz'
CERT='certificates/first_I_diagonal_general_quadratic_parent_original_threeL_all_closed.json.gz'

def compute():
 st=time.monotonic();prior=archive(PRIOR)
 for path,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,path
 field_results={};inputs=[];total=0
 for case,prefix,rsone,rone in [('t2_25over6','H',True,False),('t2_two','q0',True,True)]:
  paths=[f'research_inputs/first_I_diagonal_quadratic_parent_closed_{prefix}_{j}_integer_weights.json.gz'for j in['first','second']];inputs+=paths;positive=[]
  for path in paths:
   result=replay(path);assert result['all_original_phase_r_and_both_field_components_exact'];total+=result['integer_polynomial_products'];result.pop('positive_weights');positive.append(result);assert time.monotonic()-st<600
  coprime=poles(paths,rs_one=rsone,r_one=rone);assert coprime['nonzero_resultant_witness']['all_modular_coefficients_positive_identity_one'];points=[]
  for rp in([-1,0]if rone else[-1]):
   point=closed(case,r_power=rp);assert point['all_two_times462_phase_both_field_coefficients_exact'];total+=point['native_field_products'];points.append(point);assert time.monotonic()-st<600
  field_results[case]={'fresh_two_positive_identities':positive,'actual_poles_and_nonzero_resultant':coprime,'fresh_closed_specialization_beta_identities':points}
 code=['code/first_I_diagonal_quadratic_parent_closed_field_integer_replay.py','code/first_I_diagonal_quadratic_parent_closed_field_unit_gcd.py','code/first_I_diagonal_quadratic_parent_closed_rs_one_positive.py'];pins=[PRIOR,N1,LINEAR,SOURCE]+inputs+code
 out={'status':'ORIGINAL_GENERAL_QUADRATIC_PLUS_I_PARENT_THREEL_NECESSITY_ALL_CLOSED_COMPLETE','scope':'Characteristic0 algebraicallyclosed;original firstI diagonal mainPunitAS,n!=-1,0,3,regularu,Nakayamascalar+i,intrinsicratio+i. OriginalThreeLnecessaryatEVERYclosedcoefficientonBOTHquadraticparentpositions. With159rationaland158n1allclosed,all+i parentpositionscovered. NoThreeL/constructedmembershipassumption.','fresh_closed_field_proofs':field_results,'prior_all_other_closed_scalar_coefficients':PRIOR,'original_rational_parent_all_closed':LINEAR,'n1_all_parents_all_closed':N1,'total_native_products_in_four_parameter_identities_and_three_closed_points':total,'logical_bridge':'Source160 givesoriginalallclosedsevenkernels,ThreeLiffE=M=0,actualnilpairingbeta=baseunit*z6!=0forAS. ForH twoexactQ*P*E/Midentitieshold overK[r];forq0 twoQ*z6*P*E/Midentitieshold. Removingonlyexactdivisorsofbaseunitsandtheexplicitcoveredrs1/r1factorsleavescoprimeresiduals:degree-preservinggoodreductionandmodularBezout1proveaNONZEROchar0fieldresultant,soALLalgebraicallyclosedrpointsawaythecoveredfactorsareincluded. Atspecialrs1(andq0r1),freshQQconstantmatrixweightsandall462phase/BOTHfieldcoefficientreplaygivebeta*P*E/M=Pf-linearcombination. AS P/beta unitsforceE/Mzero. Bothrootsineachquadraticfieldarecoveredbytheexactfieldcoefficientidentities. N1glues158;allotherscalars161andallrationalparents159.','remaining':'ConstructedfamilyrecognitionfromoriginalThreeL,otherintrinsicratiosandtheirclosedparentcomplement,unconstructedPzero,otherforms,fullAS4areOPEN. Thisisnecessity,notglobalclassification.','bounds':'Everymeaningfulsource/nativeidentitystage<=120s,eachcoreandthiscombinedrun<=600s,2GiB,eachmatrix<=2mcells,eachnativepolynomialidentity<=1mproducts/24000degree/40000bit/100kterms. Producttotalreportedacrossindependentstagesisnotaconflated1mwholeruncap. No120sstoptreatedasPASS.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}}
 assert time.monotonic()-st<600;print('PASS_ORIGINAL_PLUS_I_ALL_PARENTS_THREEL_ALL_CLOSED','products',total,'seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'quadraticparentallclosedcertificate mismatch'
