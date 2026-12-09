#!/usr/bin/env python3
"""Allclosed physicalh/u polynomial source, no classificationclaim."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_after_threeL_SFU_h_u_polynomial_source import run
PRIOR='certificates/first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates_and_original_C_source.json.gz'
CERT='certificates/first_I_diagonal_after_threeL_SFU_physical_h_u_all_closed_polynomial_five_source.json.gz'
def compute():
 st=time.monotonic();prior=archive(PRIOR)
 for p,h in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 r=run();assert r['all_inverse_parameter_and_workingunit_identities_exact']and r['all720_original_source_inverse_coefficients_exact'];assert r['actual_h_u_column_degree_profiles']==[[5,12],[5,14],[2,12],[6,16],[5,14]];assert 'h^2 + 1'not in r['workingunit_order'];assert r['native_direct_polynomial_products']+r['native_products']<=1000000;pins=[PRIOR,'code/first_I_diagonal_after_threeL_SFU_h_u_polynomial_source.py'];out={'status':'ALL_CLOSED_AFTER_THREEL_PHYSICAL_H_U_SFU_POLYNOMIAL_FIVE_SOURCE_COMPLETE','fresh_actual_h_u_polynomial_five_source':r,'scope':'Physicalh/ucoveroforiginal+i quadraticparentafterprovedThreeL,allh*u*(h2-1)*(u2-1)*(u2+1)*(h2+h+1)nonzero. n=h+h^-1+1,t=u+u^-1. ALLclosedh/u includingh2+1=0(n1),noextra phaseorparameterminor. NewC5sourceexactunitphaseequivalenttooriginal163five-sourcevia169SFUcoordinatesandnativeverifiedparameter/columnunitmaps. RecognitionAS=>last2phasezeroNOTclaimed.','logical_bridge':'Forr=(h-1)(u+1)/((h+1)(u-1)),s=((u-1)/(u+1))2,y=(u-1)/(u+1),r^a*s^b=(h-1)^a/(h+1)^a * (u-1)^(2b-a)/(u+1)^(2b-a). SharedunitdenominatorclearingandFULL actual y substitutiongivepolynomials. Cayleyinverse/n/t/workingunitidentitiesnativeexact. Onlyh,u,h+-1,u+-1,u2+1,h2+h+1contentsremovedandall720sourcecoefficientsmultipliedback. New h2+1 factorwasNOTremovedasifn1recognitionproved. No unsupportedformalcomponentzeroing.','remaining':'GlobaloriginalquadraticparentrecognitionoutsidecompletedL/H/q0,otherparents/ratios/Pzero/otherforms/globalAS4 OPEN. Old16/32prime rationalweight reconstructionsFAILEDandremainWIP. Thisisnewallclosedstructuralsource,notASclassificationcompletion.','resource_controls':'Native100degree/40000bit/100kterms/1mcombineddirectpolynomial+fieldproducts;120smeaningfulstage/600swhole/2GiB.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins}};assert time.monotonic()-st<600;print('PASS_ALL_CLOSED_H_U_SFU_POLYNOMIAL_FIVE_SOURCE','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'physicalhuSFUsourcecertificate mismatch'
