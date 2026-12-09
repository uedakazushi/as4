#!/usr/bin/env python3
"""Constant determinant48 polynomial coordinates for the all-closed recognition target."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_after_threeL_global_five_source_constructed_plane import compute as prior_compute,CERT as PRIOR
from first_I_diagonal_after_threeL_constant_coordinate_recognition import run
CERT='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'
def compute():
 st=time.monotonic();p=prior_compute();assert p==archive(PRIOR);result=run();assert result['all25_polynomial_inverse_coefficients_exact_identity']and result['constructed_plane_iff_last_two_new_coordinates_zero_allclosed'];assert result['actual_coordinate_determinant']['real']==[[[0,0],'48']]
 pins=[PRIOR,'code/verify_first_I_diagonal_after_threeL_global_five_source_constructed_plane.py','code/first_I_diagonal_after_threeL_constant_coordinate_recognition.py'];out={'status':'ALL_CLOSED_CONSTRUCTED_RECOGNITION_REDUCED_TO_TWO_ADAPTED_PHASES_WITH_CONSTANT_DETERMINANT48_COMPLETE','fresh_allclosed_five_source_and_split_constructed_plane':p,'fresh_actual_constant_determinant48_adapted_coordinates':result,'scope':'Originalquadratic+i intrinsicparentafterprovedThreeL:fiveglobalphasesw;C=2(s2-10s+1)w0-2(s-11)w1+w2+2w3-6w4andBtheexplicitlinearforminrecord. Coordinatechange(w0,w1,w3+3w4,C,B)hasconstantdet48andpolynomialinverse. Theoriginalconstructedrank3planeisequivalenttoC=B=0atEVERYregularclosedr,s,includingn1. Noextra scalarorphase minor inverted.','remaining':'OriginalnecessaryPf,P/betaunit=>C=B=0 isOPEN. NoallclosedexhaustionorAS4completionclaim. FiniteP2identitiesareguidesonly.','pinned_inputs':{x:hashlib.sha256((ROOT/x).read_bytes()).hexdigest()for x in pins}};assert time.monotonic()-st<600;print('PASS_CONSTANT_DET48_ALL_CLOSED_RECOGNITION_TARGET','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'constant48recognitioncertificate mismatch'
