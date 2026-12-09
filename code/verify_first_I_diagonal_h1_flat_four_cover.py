#!/usr/bin/env python3
"""Exact positive certificate for a two-parameter diagonal h1 coefficient cover.

This proves the flat degree4 cover and its pole-free original top plane.
AS is proved only at the geometric generic diagonal parameters by the
written deformation argument,not at every closed point.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h1_conic_rank_probe import compute as minors
from first_I_diagonal_h1_polynomial_plane import frame
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_h1_flat_four_cover.json.gz'
INPUT='research_inputs/first_I_diagonal_h1_conic_positive_minor_input.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=minors();signal.alarm(max(1,int(600-(time.monotonic()-start))));C=fmpq_mpoly_ctx.get(('n','t'));n,t=C.gens();decode=lambda data:C.from_dict({tuple(m):fmpq(c)for m,c in data});assert decode(r['minor_gcd'])==n+1;weights=archive(INPUT)['weights'];total=C.constant(0);nonzero=[]
    assert len(r['minors'])==210 and len(weights)==12 and sum(len(w['weight'])for w in weights)==47
    for w in weights:
        index=w['minor_index'];assert 0<=index<210;value=decode(w['weight']);total+=value*decode(r['minors'][index]['determinant']);nonzero.append({'minor_index':index,'minor_columns':r['minors'][index]['columns'],'weight':w['weight']})
    assert total==(n-3)**4*(n+1)**3
    bad=total+decode(r['minors'][nonzero[0]['minor_index']]['determinant']);assert bad!=total,'actual positive weight corruption must be detected'
    top=frame()
    # A fresh characteristic-zero shape quotient at the proved AS fiber n=1,t=3.
    import sympy as sp
    S,F=sp.symbols('S F');conics=[]
    for literal in r['source_conics']:
        q=0
        for m,data in literal:
            c=decode(data);value=sum(sp.Rational(str(co))*3**int(ex[1])for ex,co in c.to_dict().items());q+=value*S**m[0]*F**m[1]
        conics.append(q)
    G=sp.groebner(conics,S,F);assert len(G.polys)==2;linear=G.polys[0].as_expr();quartic=G.polys[1].as_expr();assert sp.degree(linear,S)==1 and sp.degree(quartic,F)==4;image=sp.solve(linear,S)[0];assert all(not sp.rem(sp.together(q.subs(S,image)),quartic,F)for q in conics);assert sp.degree(sp.gcd(quartic,sp.diff(quartic,F)),F)==0
    parent=archive('certificates/first_I_xy_one_all_closed_original_exhaustion.json.gz');assert parent['allowed_unprocessed_parameter_count']==0;seed={'n':1,'original_t':3,'T':9,'shape_quartic':str(quartic),'S_image':str(image),'original_two_conic_identities_in_shape_quotient_exact':True,'quartic_squarefree':True,'fiber_length4_from_positive_closed_rank':True,'all4_points_AS_by_completed_xy_one_theorem':True}
    pins=[INPUT,'code/first_I_diagonal_h1_conic_rank_probe.py','code/first_I_diagonal_h1_polynomial_plane.py',top['generic_family_input'],'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_GENERIC_THREE_PARAMETER_AS_FAMILY.tex','certificates/first_I_xy_one_all_closed_original_exhaustion.json.gz','research/proofs/FIRST_I_XY_ONE_ALL_CLOSED_ORIGINAL_EXHAUSTION.tex'];report={'status':'DIAGONAL_H1_FINITE_FLAT_FOUR_COVER_FOR_ALL_N_NOT_MINUS1_3_AND_ALL_T','all210_original_conic_multiplication_minors_freshly_regenerated':True,'integer_positive_minor_identity':{'target':'(n-3)^4*(n+1)^3','nonzero_weights':nonzero,'all_polynomial_coefficients_exact':True},'source_conics':r['source_conics'],'original_polynomial_plane':top,'regular_seed':seed,'all_closed_rank6_conic_multiplication_and_finite_flat4':True,'all_original_necessary_equations_on_cover':'Writtenproof:flatuniversalconicneighborhoodallowstherestrictionofgenericoriginalPfidentities;flatdiagonalcoverandpolynomialtopthenextendtoALLclosedvalues.','geometric_generic_diagonal_h1_all4_points_Koszul_AS4':True,'arbitrary_integral_base_flat_closure_lemma':'Writtenproof:CRTandgenericrankalreadygiveA=KxB;BthenflatassummandofA.NoDedekindhypothesisneeded.','actual_weight_corruption_rejected':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Thisisoneh1componentonthetwo-parameterdiagonalsurface,notalloriginalcandidates.','AllclosedASsufficiency/fulloriginalcoverageandhquadraticbranchesremaintobeproved;fullAS4OPEN.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'diagonalh1flatfourcoverreplaymismatch'
