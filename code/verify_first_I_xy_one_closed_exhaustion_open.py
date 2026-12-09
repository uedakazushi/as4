#!/usr/bin/env python3
"""Original x=y=1 Punit AS exhaustion on an explicit allclosed open.

600s/2GiB;integer source-row replay replaces the expensive discovery RREF.
The length argument uses the embedded constructed12scheme and the
disjoint rank4dual12quotient,not merely twelve distinct closed points.
"""
import argparse,gc,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_xy_one_threeL_nine_source import source
from first_I_xy_one_positive_row_replay import Replay
from first_I_xy_one_dual_quotient_closed_poles import compute as dual_poles
from first_I_simple_xy_one_full_Pf_exhaustion import compute as generic_identities
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_xy_one_closed_exhaustion_open.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));Q,Pf,P,spec=source();proposal=archive('research_inputs/first_I_xy_one_rank_atlas_A_positive_rows.json.gz');r=Replay(Q,Pf,spec).run(proposal);del proposal;gc.collect();assert r['counts']['integer_row_identities']==79 and r['counts']['integer_trace_identities']==64;assert r['source_localization_degree']==548 and r['conclusion']['source_rank_lower']==471 and r['conclusion']['boundary_rank_lower']==330
    exact=generic_identities();assert exact['generic_compact_length']==24 and exact['original_Punit_necessary_scheme_reduced_length']==12;signal.alarm(max(1,int(600-(time.monotonic()-start))));dual=dual_poles();signal.alarm(max(1,int(600-(time.monotonic()-start))));A=fmpz_poly(r['squarefree_source_localization_polynomial']);B=fmpz_poly(dual['squarefree_tau_polynomial']);D=Replay.primitive((A//A.gcd(B))*B);assert D.degree()==563 and D.gcd(D.derivative()).degree()==0 and D(0)==D(2)==D(4)==0 and D(9)
    for d in[A,B]:assert not D%d
    assert D(3)and D.gcd(fmpz_poly([96,-744,493,-104,8])).degree()==0 and D.gcd(fmpz_poly([32,-10,1])).degree()==0
    factorization=D.factor();product=fmpz_poly([1])
    for f,e in factorization[1]:assert e==1;product*=f
    assert Replay.primitive(product)==D
    # The h=1 two line components intersect only at[S:U:V]=[-1/2:1:1].
    # Its second conic is(T-2)(T-4),so the length2+2 schemes are disjoint.
    T=sp.Symbol('T');s,u=-sp.Rational(1,2),sp.Integer(1);q2=-4*s*s*T*T+24*s*s*T-2*s*u*T*T+16*s*u*T+8*u*u+u*T*T-4*u*T;assert sp.expand(q2-(T-2)*(T-4))==0
    pins=['code/first_I_xy_one_threeL_nine_source.py','code/first_I_xy_one_positive_row_replay.py','code/first_I_xy_one_dual_quotient_closed_poles.py','code/first_I_simple_xy_one_full_Pf_exhaustion.py','research_inputs/first_I_xy_one_rank_atlas_A_positive_rows.json.gz','research_inputs/first_I_xy_one_threeL_positive_prefix_and_bulk_selection_WIP.json.gz','certificates/first_I_simple_xy_one_generic_exhaustion.json.gz','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz','certificates/first_I_hi_F2_Punit_AS.json.gz','certificates/first_I_h1_all_projective_fibers_AS.json.gz','research/proofs/FIRST_I_HI_ALL_CLOSED_CONSTRUCTED_COMPLETE.tex','research/proofs/FIRST_I_H1_ALL_PROJECTIVE_FIBERS_COMPLETE.tex']
    # In the geometric disjointness statement below,rank<=4 refers to the
    # support of the dual quotient.The constant matrix hasrank4 overK;
    # overK[epsilon] its6Pfaffians may be epsilon-multiples.Their squares
    # vanish,which is enough to separate it scheme-theoretically from the
    # constructedrank6 family.The proof makes this distinction explicit.
    report={'status':'ORIGINAL_XY_ONE_ALL_CLOSED_PUNIT_AS_CANDIDATE_EXHAUSTION_ON_EXPLICIT_DEGREE563_OPEN','fresh_positive_original_row_and_boundary_replay':r,'fresh_specialized_dual_quotient_poles':dual,'all_restricted_original_Q_tangent_Pf_and_P_identities_replayed':True,'uniform_closed_source_rank_upper':'All472minors are polynomiallyzero by genericrank471;phase descent is checked by fresh original coefficient restoration.','constructed_coefficient_scheme':{'length':12,'h1_two_disjoint_length2_schemes':True,'h1_branch_intersection_obstruction':'(T-2)(T-4)','hi_two_disjoint_flat_length4_schemes':'provedallclosedprojectiveconicsandplaneembeddings','h1_hi_plane_separation':'provedallclosedminor2-T','all_constructed_geometric_points_have_full_original_rank6':'h1/hiPunit;hiPzeroF2fulltensor theorem','not_an_AS_assertion_over_nonreduced_coefficient_bases':True},'allclosed_length_sandwich':{'source_affine_upper':24,'embedded_constructed_scheme_length':12,'surjective_rank4_dual_scheme_length':12,'disjointness':'rank6 constructed versus rank<=4dual,with an invertiblerank4block','result':'originalnecessaryscheme is the disjoint union of these length12schemes;its rank6/Punit part is exactly constructedPunit'},'squarefree_QQ_exclusion_polynomial':list(map(int,D.coeffs())),'exclusion_degree':563,'squarefree_factors':[[list(map(int,f.coeffs())),e]for f,e in factorization[1]],'allowed_unprocessed_parameter_upper_bound':560,'full_allclosed_classification_on_this_open':'ActualreflectionJ/fullAutGm andh1/hi labels from the completedconstructed theorem;bothNakayamasigns remain distinct.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The560allowedexcludedvalues are notassertedASorNONASaswholeoriginalfibers.','Theconstructedh1/hi closedclassification itself hasno unresolvedclosedpoints,but originalcandidateexhaustion outside thisopen remainsOPEN.','OtherformsandfullAS4remainOPEN.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'closed original xy1 exhaustion open replay mismatch'
