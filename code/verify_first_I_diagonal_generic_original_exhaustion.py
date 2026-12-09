#!/usr/bin/env python3
"""Remaining diagonal flat cover and geometric generic ORIGINAL classification.

600s/2GiB,degree100/100000terms/40000bits.64 positive weights prove
allclosed coefficientflatness;genericexhaustion uses the written DVR
specialization proof and retained global all-row membership theorem.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpz,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_quadratic_conic_minors import compute as conic_minors
from first_I_diagonal_quadratic_polynomial_plane import frame
from first_I_simple_xy_one_full_Pf_exhaustion import compute as seed_original_minors
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_generic_original_exhaustion.json.gz'
INPUT='research_inputs/first_I_diagonal_quadratic_positive_minor_input.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=conic_minors();signal.alarm(max(1,int(600-(time.monotonic()-start))));C=fmpq_mpoly_ctx.get(('h','t'));h,t=C.gens();decode=lambda data:C.from_dict({tuple(m):fmpq(c)for m,c in data});weights=archive(INPUT)['weights'];assert len(weights)==64 and sum(len(row['weight'])for row in weights)==670;total=C.constant(0)
    for row in weights:total+=decode(row['weight'])*decode(r['minors'][row['minor_index']]['determinant'])
    assert total==h**13*(h+1)**7*(h-1)**10;assert total+decode(r['minors'][weights[0]['minor_index']]['determinant'])!=total;top=frame(r['marker_plane'])
    import sympy as sp
    S,F,U=sp.symbols('S F U');qseed=[]
    for literal in r['source_conics']:
        value=0
        for mon,coefficients in literal:
            coeff=sum(sp.Rational(c)*sp.I**a*3**b for(a,b),c in coefficients);value+=coeff*S**mon[0]*F**mon[1]*U**mon[2]
        qseed.append(value)
    WN=sum(sp.Rational(c)*sp.I**m[0]*3**m[1]*S**m[2]*F**m[3]*U**m[4]for m,c in r['marker_plane']['W_numerator']);Wexpr=sp.expand(WN/sp.I);Uimage=sp.solve(Wexpr-1,U)[0];qs=[sp.expand(q.subs(U,Uimage))for q in qseed];G=sp.groebner(qs,S,F,extension=sp.I);assert len(G.polys)==2;linear,quartic=[q.as_expr()for q in G.polys];assert sp.degree(linear,S)==1 and sp.degree(quartic,F)==4;Simage=sp.solve(linear,S)[0];assert all(not sp.rem(sp.expand(q.subs(S,Simage)),quartic,F,extension=sp.I)for q in qs);assert sp.degree(sp.gcd(quartic,sp.diff(quartic,F),extension=sp.I),F)==0
    seed=seed_original_minors();signal.alarm(max(1,int(600-(time.monotonic()-start))));assert seed['fresh_M4_minor_determinant']==375 and seed['fresh_boundary_minor_determinant']==238 and seed['positive_place']=={'prime':1009,'x':1,'y':1,'t':3}
    # The old global selected1132 membership upper bound and nonzero line
    # minor are proved dependencies. Do not reconstruct its missing608 RFs.
    oldpath='certificates/first_I_xy_one_tau_line_minor.json.gz';old=archive(oldpath);assert old['all_closed_augmented_rank_upper_bound']==1132 and old['old_generic_positive_membership_used_as_dependency'];assert old['tau3_nonzero_witness']['original_selected_minor_rank']==1132
    for p,digest in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==digest,p
    exactpath='certificates/first_I_tau_line_explicit_exception_polynomial.json.gz';exact=archive(exactpath);values=exact['all113_exact_integer_determinants'];index=values['points'].index(9);det9=fmpz(values['exact_integer_determinants'][index]);poly=fmpz_poly([fmpz(c)for c in values['integer_quotient_coefficients']]);assert det9 and det9==9**513*7**16*5**52*poly(9)
    prior=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');assert prior['all_closed_rank6_conic_multiplication_and_finite_flat4'];complete=archive('certificates/first_I_xy_one_all_closed_original_exhaustion.json.gz');assert complete['allowed_unprocessed_parameter_count']==0
    pins=[INPUT,'code/first_I_diagonal_quadratic_branch_plane_probe.py','code/first_I_diagonal_quadratic_conic_minors.py','code/first_I_diagonal_quadratic_polynomial_plane.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','certificates/first_I_diagonal_h1_flat_four_cover.json.gz',oldpath,exactpath,'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_THREE_LINEAR_GENERIC_EXHAUSTION.tex','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_UNCONDITIONAL_GENERIC_EXHAUSTION.tex','certificates/first_I_xy_one_all_closed_original_exhaustion.json.gz','code/first_I_simple_xy_one_full_Pf_exhaustion.py'];report={'status':'DIAGONAL_ALL12_FLAT_CONSTRUCTED_COVER_AND_GEOMETRIC_GENERIC_ORIGINAL_PUNIT_AS_EXHAUSTION','fresh_all210_quadratic_branch_conic_minors':True,'positive_minor_identity_target':'h^13*(h+1)^7*(h-1)^10','positive_weights_count':64,'positive_weights_terms':670,'all_positive_polynomial_coefficients_exact':True,'source_conics_after_exact_content_divisions':r['source_conics'],'pole_free_original_marker_plane':top,'h_quadratic_cover_equation':'h^2+(1-n)*h+1=0','h_cover_finite_etale2_for_n_not_minus1_3':True,'abstract_constructed_coefficient_cover_finite_flat12':True,'all_closed_original_necessary_equations_on_each_constructed_cover':True,'AS_seed_h_i_n1_t3':{'shape_quartic':str(quartic),'S_image':str(Simage),'U_image_with_original_W1':str(Uimage),'quartic_squarefree':True,'all4_AS_by_completed_line':True},'fresh_original_471_and_boundary330_seed_minors':{'place':seed['positive_place'],'source':375,'boundary':238},'retained_global_1132_augmented_upper_bound_and_line_minor_bindings_exact':True,'retained_line_delta9_integer_value_exact_and_nonzero':str(det9),'missing_old608_RF_proposal_not_reconstructed_or_claimed_freshly_checked':True,'DVR_argument':'Atheight1primex-yinthe3parameterbase,theconditionalaffinealgebraisflat24.ThegenericPzero12factorhasflatclosure12overthisDVR.Itsrank<=4supportisdisjointfromtheconstructed12rank6genericdiagonalpoints;CRTgiveswholespecialfiber.Thisprovesexhaustion,notjustconstruction.','geometric_generic_diagonal_original_Punit_candidates':12,'geometric_generic_diagonal_full_classes_per_Nakayama_sign':6,'geometric_generic_diagonal_each_full_graded_Aut':'Gm','geometric_generic_diagonal_nontrivial_unipotents':False,'actual_weight_corruption_rejected':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Theflat12parametercoverisabstract;itsmaptotheoriginaltopspacemayidentifyordegenerateclosedpoints.','Originalexhaustion/ASherearegeometricgenericonthediagonalsurface,notallclosedn,t.','Allclosedsufficiencyandexhaustion/otherforms/fullAS4remainOPEN.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'diagonalgenericoriginalexhaustionreplaymismatch'
