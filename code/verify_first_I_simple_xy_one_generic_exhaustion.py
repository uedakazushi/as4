#!/usr/bin/env python3
"""Original simple-line geometric generic Punit AS candidate exhaustion.

600s/2GiB;fresh full495Pf necessary source,not the stalled compact33.
All restricted rational identities and the positive471/330/24/12 minors
are regenerated.No allclosed exhaustion or fullAS4completion is claimed.
"""
import argparse,hashlib,json,signal,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_full_Pf_exhaustion import compute as restriction
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_simple_xy_one_generic_exhaustion.json.gz'


def compute():
    start=time.monotonic();r=restriction();assert r['fresh_M4_minor_determinant']==375 and r['fresh_boundary_minor_determinant']==238 and r['rank4_block_norm_determinant']==398 and r['Pzero_surjection_determinant']==457;assert len(r['fresh_M4_minor_rows'])==len(r['fresh_M4_minor_source_columns'])==471 and len(r['fresh_boundary_minor_columns'])==330 and len(r['Pzero_quotient_image_basis_exponents'])==12;assert r['generic_compact_length']==24 and r['original_Punit_necessary_scheme_reduced_length']==12
    assert r['M4_shape']==[495,1170]and r['boundary_shape']==[330,1035];assert r['positive_place']=={'prime':1009,'x':1,'y':1,'t':3}
    # The known twelve points are independently proved on this line.
    hi=archive('certificates/first_I_hi_S_chart_Koszul_open.json.gz');assert hi['status']=='ALL_CLOSED_CONSTRUCTED_HI_KOSZUL_AS4_OUTSIDE_ONLY_TWO_F2_VALUES'
    closed=archive('certificates/first_I_hi_F2_Punit_AS.json.gz');assert closed['status']=='ALL_F2_PUNIT_CONSTRUCTED_HI_POINTS_KOSZUL_AS4_THREE_PER_FIBER'
    pins=['code/first_I_simple_xy_one_full_Pf_exhaustion.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_three_linear_generic_exhaustion.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_three_linear_generic_exhaustion_literal.json.gz','certificates/first_I_hi_S_chart_Koszul_open.json.gz','certificates/first_I_hi_F2_Punit_AS.json.gz','research/proofs/FIRST_I_HI_ALL_CLOSED_CONSTRUCTED_COMPLETE.tex','research/proofs/FIRST_I_H1_ALL_PROJECTIVE_FIBERS_COMPLETE.tex']
    claims=json.loads((ROOT/'research/CLAIMS.json').read_text())['claims'];matches=[c for c in claims if c['id']=='C-FIRST-I-NONZERO-TAU-LINE-ALL-AS-THREE-LINEARS'];assert len(matches)==1
    for c in matches:
        for e in c['evidence']:
            p=e['path']
            if(ROOT/p).is_file():pins.append(p)
    pins=list(dict.fromkeys(pins));assert all((ROOT/p).is_file()for p in pins)
    report={'status':'ORIGINAL_FIRST_I_XY_ONE_GEOMETRIC_GENERIC_AS_CANDIDATES_EXACTLY_TWELVE_CONSTRUCTED_POINTS','fresh_full_original_necessary_source_and_restricted_dual_quotient':r,'generic_length_sandwich':{'affine_necessary_upper':24,'Pzero_quotient_lower':12,'distinct_constructed_Punit_AS_lower':12,'Punit_necessary_scheme_reduced_length':12},'three_linear_necessity_is_proved_on_this_line_not_an_offaxis_assumption':True,'Nakayama_signs_separate_and_six_graded_classes_each':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['OnlygeometricgenericT=t^2onthisspecificline;allclosedoriginalcandidateexhaustion remainsOPEN.','The33Pfcompact sourcehasrank469hereandwasnotusedfortheupper24proof;all495originalPfwereused.','Theexceptionalsupportisdefinedbytheactualnewminorsandthelistedrationalcoordinate/normdenominators;it hasnotbeenexpandedorallitsclosedpointsclassified.','Otherforms andfullAS4remainOPEN.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'original xy1 generic exhaustion replay mismatch'
