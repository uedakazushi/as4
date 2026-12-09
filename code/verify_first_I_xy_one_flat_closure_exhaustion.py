#!/usr/bin/env python3
"""Remove the dual-coordinate poles using the proved flat-closure lemmas.

The existing195 required checks remain.The original full integer replay
is a pinned proved dependency;this checks its exact bindings and all new
polynomial consequences,not a new independent row replay.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_xy_one_flat_closure_exhaustion.json.gz'


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive('certificates/first_I_xy_one_closed_exhaustion_open.json.gz');assert old['status']=='ORIGINAL_XY_ONE_ALL_CLOSED_PUNIT_AS_CANDIDATE_EXHAUSTION_ON_EXPLICIT_DEGREE563_OPEN'
    for p,h in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
    rows=old['fresh_positive_original_row_and_boundary_replay'];assert rows['counts']['integer_row_identities']==79 and rows['counts']['integer_trace_identities']==64 and rows['conclusion']['source_rank_lower']==471 and rows['conclusion']['boundary_rank_lower']==330;E=fmpz_poly(rows['squarefree_source_localization_polynomial']);D=fmpz_poly(old['squarefree_QQ_exclusion_polynomial']);dual=fmpz_poly(old['fresh_specialized_dual_quotient_poles']['squarefree_tau_polynomial']);assert E.degree()==548 and E.gcd(E.derivative()).degree()==0 and not D%E;removed=D//E;assert removed.degree()==15 and removed.gcd(E).degree()==0 and not dual%removed;assert E(0)==E(2)==E(4)==0 and E(3)and E(9);assert E.gcd(fmpz_poly([96,-744,493,-104,8])).degree()==0 and E.gcd(fmpz_poly([32,-10,1])).degree()==0
    expected=fmpz_poly([1])
    for p in[[1,2],[-18,5],[-1,1],[8,-4,1],[1,-2,2],[16,-4,1],[2809,-1416,180],[4470,-6622,3508,-793,65]]:expected*=fmpz_poly(p)
    primitive=lambda p:p//fmpz_poly([__import__('math').gcd(*(abs(int(c))for c in p.coeffs()))]);assert primitive(expected)==primitive(removed);factorization=E.factor();product=fmpz_poly([1])
    for p,e in factorization[1]:assert e==1;product*=p
    assert primitive(product)==primitive(E)
    pins=['certificates/first_I_xy_one_closed_exhaustion_open.json.gz','certificates/first_I_simple_xy_one_generic_exhaustion.json.gz','certificates/first_I_hi_F2_Punit_AS.json.gz','certificates/first_I_h1_all_projective_fibers_AS.json.gz','research/proofs/FIRST_I_XY_ONE_EXPLICIT_CLOSED_EXHAUSTION_OPEN.tex','research/proofs/FIRST_I_HI_ALL_CLOSED_CONSTRUCTED_COMPLETE.tex','research/proofs/FIRST_I_H1_ALL_PROJECTIVE_FIBERS_COMPLETE.tex'];report={'status':'ALL_CLOSED_ORIGINAL_XY_ONE_PUNIT_AS_EXHAUSTION_ON_SOURCE548_OPEN_BY_FLAT_CLOSURE','previous_original_positive_row_replay_bindings_exact':True,'previous_original_positive_row_counts':rows['counts'],'squarefree_source_localization_polynomial':list(map(int,E.coeffs())),'source_exclusion_degree':548,'allowed_unprocessed_parameter_upper_bound':545,'all15_removed_dual_coordinate_poles':list(map(int,primitive(removed).coeffs())),'all_factor_products_squarefree_coprime_divisions_exact':True,'all_original_ramification_and_F2_values_still_covered':True,'flatness_proof':'Thequartic cokernel is locallyfree24;emptyboundary gives a surjectiononto the affinealgebra;genericlength24 makes itskernel a torsionfree moduleofrankzero,soitvanishes.','flat_closure_proof':'OvertheDedekind rho/i base,theimageofA in thegenericdual12factor isfinite torsionfree,thusflat12;its6Pf squares andP vanish.Rank6constructed12 isdisjoint;CRTandgenericrank give theglobalproduct.','no_noncommutative_domain_or_noetherian_assumption_added':True,'computational_scope':'Exactcurrenthashbindingsandnewpolynomialconsequences only;not a newindependentrowreplay.Theoldfullreplaycommandis retained.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The545remainingallowedvalues are notassertedNONAS;othercharts/forms/fullAS4remainOPEN.','Rank4ofthedualclosure isastatementaboutgeometric support;6Pf maybenilpotent.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'flat closure source548 exhaustion replay mismatch'
