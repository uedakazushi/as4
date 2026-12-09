#!/usr/bin/env python3
"""All-closed five-source and primitive rank2 constructed-recognition target."""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from first_I_diagonal_plus_i_after_threeL_global_five_and_plane import run as source,SOURCE
from first_I_diagonal_plus_i_after_threeL_primitive_recognition_rows import run as rows
PRIOR='certificates/first_I_diagonal_general_quadratic_parent_original_threeL_all_closed.json.gz'
PLANE='certificates/first_I_diagonal_generic_original_exhaustion.json.gz'
CERT='certificates/first_I_diagonal_after_threeL_global_five_source_and_primitive_two_row_constructed_recognition_target.json.gz'
def compute():
 st=time.monotonic();p=archive(PRIOR)
 for name,digest in p['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
 a=source();b=rows();assert a['all10_EM_kernel_and25_unit_projection_coefficients_exact']and a['all_constructed_parent_inclusion_and_original_top_equalities_exact']and a['all9_QW_identity_and15_JW_zero_and25_projector_idempotence_exact'];assert b['all4_right_inverse_coefficients_exact_identity']and b['all25_J_factorization_and10_AJ_BJ_equal_rows_exact'];assert a['every_regular_closed_point_extra_linear_recognition_rank']==2
 pins=[PRIOR,SOURCE,PLANE,'code/first_I_diagonal_plus_i_after_threeL_global_five_and_plane.py','code/first_I_diagonal_plus_i_after_threeL_primitive_recognition_rows.py'];out={'status':'ALL_CLOSED_ORIGINAL_THREEL_QUADRATIC_PARENT_FIVE_SOURCE_AND_PRIMITIVE_TWO_ROW_CONSTRUCTED_RECOGNITION_TARGET_COMPLETE','fresh_original_allclosed_five_source_and_split_constructed_plane':a,'fresh_primitive_real_rank2_recognition_rows':b,'scope':'Original+i intrinsicquadraticparent afterprovedThreeL,n!=-1,0,3,regularu;fullfivesourceatEVERYregularclosedr,s(includingn1). OriginalASmustbelongtofive-source;constructedrank3planeisexactlyA=B=0,withglobalunitrightinverseandadaptedfivecoordinateunitdet-48(s+1). No additional scalar exclusion.','remaining':'Pf,P/betaunit=>A=B=0 IS OPEN;noallclosedconstructedrecognitionorAS4completionclaim. Rationalparentanalogandotherintrinsicratiosareseparate. FiniteP2positiveidentitiesareonlyguides.','pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 assert time.monotonic()-st<600;print('PASS_ALL_CLOSED_FIVE_SOURCE_AND_PRIMITIVE_CONSTRUCTED_TARGET','seconds',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();out=compute()
 if a.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'five-source-constructed-target certificate mismatch'
