#!/usr/bin/env python3
"""All-closed hi coefficient degenerations and conditional full isomorphisms.

600s/2GiB whole;all stored native entries degree100/40000bits.
No new closed Koszul/AS sufficiency is inferred from these invariants.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_projective_resultant_matrix import compute as resultants
from first_I_h_closed_plane_separation import compute as separation
from first_I_hi_projective_conics import compute as conics
from first_I_hi_quartic_coefficient_algebra import decode_field
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=resultants();s=separation();c=conics();signal.alarm(max(1,int(600-(time.monotonic()-start))))
    parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz');assert json.loads(json.dumps(c))==parent['all_closed_conic_cover']
    T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);d=r['closed_discovery'];get=lambda name:decode_field(B,d[name]['native']);value=lambda name:B.to_sympy(get(name))
    branch=sp.Poly(8*T**4-104*T**3+493*T**2-744*T+96,T,domain=sp.QQ_I);boundary=sp.Poly(T**2-10*T+32,T,domain=sp.QQ_I)
    assert get('pencil_discriminant')==B(128*sp.I*T**8*(T-4)**4*branch.as_expr())
    expected=B(-2**18*sp.I*T**22*(T-4)**4*(T-2)**4*boundary.as_expr());assert get('projective_main_P_resultant')==expected
    assert decode_field(B,r['projective_cleared_P_resultant'])==expected*decode_field(B,r['clearing_scalar'])**4
    assert branch.gcd(branch.diff()).degree()==boundary.gcd(boundary.diff()).degree()==0
    assert branch.gcd(boundary).degree()==0
    def polynomial_pair(f):
        a,b=sp.fraction(sp.cancel(f));return sp.Poly(a,T,domain=sp.QQ_I),sp.Poly(b,T,domain=sp.QQ_I)
    coprime=[]
    for label,poly in [('ramification',branch),('Pzero',boundary)]:
        assert poly.gcd(sp.Poly(T*(T-2)*(T-4),T,domain=sp.QQ_I)).degree()==0
        for name in ['chart_V_resultant','chart_S_resultant','marked_S_Krylov_determinant']:
            a,b=polynomial_pair(value(name));assert poly.gcd(a).degree()==poly.gcd(b).degree()==0;coprime.append([label,name])
    a,b=polynomial_pair(value('marked_S_primitive_quartic_discriminant'));quotient,remainder=a.div(branch);assert remainder.is_zero and branch.gcd(quotient).degree()==branch.gcd(b).degree()==0
    # In the allowed P-boundary fibers, the affine determinant has a simple
    # zero and all four geometric conic points are reduced.
    a,b=polynomial_pair(value('affine_main_P_norm'));quotient,remainder=a.div(boundary);assert remainder.is_zero and boundary.gcd(quotient).degree()==boundary.gcd(b).degree()==0
    # Two binary Sylvester determinants independently reconstruct both chart
    # resultants from the original homogeneous conics.
    from first_I_hi_native_quotient import determinant,gaussian_poly
    tables=[{tuple(row['monomial']):gaussian_poly(B,row['coefficient'])for row in q}for q in c['conics_monomial_coefficient_tables']]
    for variable,fixed,zero,name in[(0,1,2,'chart_V_resultant'),(1,2,0,'chart_S_resultant')]:
        coeff=[]
        for q in tables:
            cc=[B.zero]*3
            for m,v in q.items():
                if not m[zero]:cc[m[variable]]+=v
            coeff.append(cc[::-1])
        a,b=coeff;M=[[a[0],a[1],a[2],B.zero],[B.zero,a[0],a[1],a[2]],[b[0],b[1],b[2],B.zero],[B.zero,b[0],b[1],b[2]]];assert determinant(B,M)==get(name)
    # The actual two-coordinate minors give a uniform separation even when
    # the cubic-root recovery coordinate S vanishes.
    for n,rec in enumerate(s['all_three_pairs']):
        assert rec['remaining_after_0_2_4']=='1';assert len(rec['minors'])==1
        m=rec['minors'][0];det=decode_field(B,m['native_determinant']);weight=decode_field(B,m['positive_Bezout_weight']);g=decode_field(B,rec['exact_Bezout_gcd']);assert weight*det==g==B(T-2)
        assert det==B((1 if n<2 else 4)*(2-T))
        assert weight*(det+1)!=g
    # A literal alteration of the main-P scalar identity is also rejected.
    assert get('projective_main_P_resultant')!=expected+B.one
    pins=['code/first_I_hi_closed_discriminants.py','code/first_I_hi_projective_resultant_matrix.py','code/first_I_h_closed_plane_separation.py','code/first_I_h_native_projective_frame.py','code/first_I_hi_native_quotient.py','certificates/first_I_hi_native_quartic_generic_AS.json.gz','certificates/first_I_hi_reflection_generic_classes.json.gz','certificates/first_I_h1_all_projective_fibers_AS.json.gz','research/proofs/FIRST_I_PZERO_INTRINSIC_COMMUTATOR_BRIDGE.tex','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex']
    report={'status':'HI_ALL_CLOSED_PFAFFIAN_BOUNDARY_RAMIFICATION_AND_CONDITIONAL_FULL_CONSTRUCTED_ISOMORPHISMS',
        'fresh_original_projective_resultant_and_native_Macaulay_matrices':r,'fresh_original_h_plane_separation':s,
        'branch_polynomial':'8*T^4-104*T^3+493*T^2-744*T+96','Pzero_parameter_polynomial':'T^2-10*T+32',
        'all_branch_roots_simple_and_disjoint_from_Pzero':True,'all_declared_chart_and_Krylov_coprimalities_exact':coprime,'primitive_quartic_discriminant_has_exactly_simple_branch_zeros':True,
        'ramification_fibers':'Exactly4 allowed parameter values;each hi cover has one double point and two simple points,three geometric points,total length4.',
        'Pzero_fibers':'Exactly2 allowed parameter values;each hi cover has exactlyone Pzero point and three Punit points,all4 reduced.',
        'all_other_allowed_fibers':'Four reduced Punit geometric coefficient points per h=i plane;chart poles do not remove them.',
        'conditional_closed_isomorphism_theorem':'For every constructed hi point which is AS and Punit,full graded Aut and trivial-unipotent centralizer are Gm,and there are no nontrivial unipotents.T and the actual hi projective point label its full isomorphism class after identifying the conjugate branch by the actual J map.No such point is isomorphic to the completedh1 family,includingS=0.',
        'actual_changed_plane_minor_and_P_resultant_rejected':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['Coefficient geometry/conditional isomorphisms do not establish AS at the remaining closed hi fibers.','Pzero points must use actual full flattening relations and existing positive-commutator classification,not the first6-column basis.','No original candidate exhaustiveness or fullAS4 completeness is asserted.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'closed hi degeneration/isomorphism replay mismatch'
