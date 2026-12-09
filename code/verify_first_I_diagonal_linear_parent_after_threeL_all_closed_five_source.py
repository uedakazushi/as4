#!/usr/bin/env python3
"""Allclosed rational-parent five source, split h1 plane and n/u polynomials."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_linear_parent_after_threeL_five_source import run as five
from first_I_diagonal_linear_parent_n_u_polynomial_source import run as physical
from first_I_diagonal_h1_polynomial_plane import frame
PRIOR='certificates/first_I_diagonal_general_linear_parent_original_threeL_all_closed.json.gz'
H1='certificates/first_I_diagonal_h1_flat_four_cover.json.gz'
CERT='certificates/first_I_diagonal_linear_parent_after_threeL_all_closed_split_five_SFW_unit_source.json.gz'
def compute():
 st=time.monotonic()
 for path in (PRIOR,H1):
  prior=archive(path)
  for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 assert frame()==archive(H1)['original_polynomial_plane'];f=five();p=physical();assert f['all49_positive_seven_kernel_coverage_coefficients_exact']and f['all288_global12_inverse_both_xi_coefficients_exact'];assert f['all720_original_C_inverse_both_xi_coefficients_exact']and f['all36_original_constructed_plane_inclusion_both_xi_coefficients_exact']and f['all9_constructed_QW_split_both_xi_coefficients_exact']and f['all50_coordinate_inverse_both_xi_coefficients_exact'];assert p['all720_original_C_column_inverse_coefficients_exact']and p['all15_actual_SFW_top_coordinate_coefficients_exact'];assert p['actual_C_column_n_u_degree_profiles']==[[2,12],[3,14],[1,10],[2,12],[3,16]];assert 'n - 1'not in f['workingunit_order']and'n - 1'not in p['workingunit_order']
 pins=[PRIOR,H1,'code/first_I_diagonal_linear_parent_nt_arithmetic.py','code/first_I_diagonal_linear_parent_after_threeL_five_source.py','code/first_I_diagonal_linear_parent_n_u_polynomial_source.py','code/first_I_diagonal_h_u_split_quadric_frame.py'];out={'status':'ALL_CLOSED_RATIONAL_PARENT_AFTER_THREEL_SPLIT_FIVE_SFW_UNIT_COORDINATES_AND_PHYSICAL_N_U_POLYNOMIAL_SOURCE_COMPLETE','fresh_allclosed_linear_parent_five_and_h1_split':f,'fresh_physical_n_u_polynomial_five_source':p,'scope':'Original+i intrinsicratio+i rationalparent(A,C)=(1/u,(1-n)/u),n!=-1,0,3,regularu,afterprovedoriginalThreeL159. ALLclosedincludingn1. SFWactualoriginaltop4,top5,top11;twoothercoordinateszeroiffconstructedh1topplane.','logical_bridge':'ActualL0/Msevenrows haveunitpivotsphase6and1;49positivecoefficientsproveALLkernelcoverage. Global12Tunitinverse576scalarcoefficientsgivesleftinversetop5withoutnew5minor. Literalpolefreeh1planeinclusion36andQW9BOTHxicomponentsverifyallsplit. SFW+residualtwo rows havecoordinateNormdet exactly16*(n+1)^2*t^4*(t2-4)^6,unitincludingn1. BOTHinverseproducts50entries/BOTHxi andall720Cbackentries/BOTHxi nativeexact. Actualt=u+u^-1,xi=u-u^-1 mapplusbaseunitcolumnchangesgiveQQ[n,u]polynomialC5withprofiles2/12,3/14,1/10,2/12,3/16;all720Ccoefficientsbackandactual15SFWtopcoefficientsverified. n-1neverinverted.','remaining':'Thisisexactsourceequivalence/splittargetdefinition,NOToriginalAS=>ell/mzeroorh1K4recognition. GeneralquadraticparentsCOMPLETE171;generalrationalparentrecognition,otherintrinsicratios/globalAS4OPEN.','resource_controls':'Eachstage1mproducts/100degree/40000bit/100kterms;120smeaningfulstage/600swhole/2GiB. Temporaryglobal12inversefieldpivotsarenotdeclaredunits;finalallentriesanddetnormunitdenominatorsreplayed.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};assert time.monotonic()-st<600;print('PASS_ALLCLOSED_RATIONAL_PARENT_SPLIT_FIVE_SFW_PHYSICAL_SOURCE',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'rationalsplitfivesourcecertificate mismatch'
