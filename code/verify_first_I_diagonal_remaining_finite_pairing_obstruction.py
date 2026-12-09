#!/usr/bin/env python3
"""Finite pairing obstruction on the remaining-marker rational nil cover.

This proves two perfect pairings outside at most624 coefficient pairs in
the specified actual coefficient chart. Rank lower bounds for the four
plane colons, other coefficient charts, and complete AS4 remain open.
100degree coordinates;1600degree scalar identities;120s/600s/2GiB.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_witnesses import run as witness
from first_I_diagonal_remaining_rational_nil_mixed_norm_probe import run as norm
from first_I_diagonal_remaining_rational_nil_pairing_cover_probe import run as cover
from first_I_diagonal_remaining_rational_nil_pairing_poles import run as poles
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_remaining_finite_pairing_obstruction.json.gz'


def clean(x):
    if isinstance(x,dict):return{k:clean(v)for k,v in x.items()if k!='seconds'}
    if isinstance(x,list):return[clean(v)for v in x]
    return x


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));charts={};norms={}
    for c in[1,3]:
        stage();charts[str(c)]=witness(c)[-1];stage();norms[str(c)]=norm('pair',c)
    stage();positive=cover();stage();po=poles();return finish(charts,norms,positive,po,start)


def finish(charts,norms,positive,po,start):
    h,u=sp.symbols('h u');K=ScalarField(h,u);H,U=K(h),K(u);n=H+1+1/H;t=U+1/U;T=t*t;L=n+1-T;M=(n-1)**2-T;HH=T*T+(n*n-3*n-8)*T+(n-5)**2*(n+1);E=H*H*U**4-4*H*H*U*U+H*H+H*U*U+U*U
    F=H**6*U**8+2*H**6*U**4+H**6+4*H**5*U**6-16*H**5*U**4+4*H**5*U*U+4*H**4*U**6-12*H**4*U**4+4*H**4*U*U+2*H**3*U**8-32*H**3*U**6+76*H**3*U**4-32*H**3*U*U+2*H**3+4*H*H*U**6-12*H*H*U**4+4*H*H*U*U+4*H*U**6-16*H*U**4+4*H*U*U+U**8+2*U**4+1
    x=H+1/H;assert E==U*U*(H*H*t*t-6*H*H+H+1);assert F==H**3*U**4*((x**3-3*x+2)*T*T+4*(-x**3+x*x+4*x-12)*T+4*(x-6)*(x*x-8))
    domain=H*(H*H-1)*U*(U**4-1)*L*M*HH*E*F
    # A rational domain condition includes its denominator, and the original
    # explicit h,u units. Cancelling a rational expression must not remove
    # those open conditions from the support test.
    support=domain.real*domain.den*H.real*U.real
    polynomial=lambda text:K.native(sp.sympify(text.replace('^','**'))).real
    def supported(f):
        g=f.gcd(support);assert g and (f//g).total_degree()==0,str(f)
    for p in po['irreducible_actual_pole_support']:supported(polynomial(p))
    for c,report in norms.items():
        prim=next(a for a in report['factorizations']if a['name']=='norm_QQ_primitive_numerator');assert len(prim['factors'])==1 and prim['factors'][0]['powers']==2
        for record in report['factorizations']:
            if record is prim:continue
            for f in record.get('factors',[]):supported(polynomial(f['polynomial']))
    b4=polynomial(positive['factors'][0]['factor']['polynomial']);assert b4.degrees()==(4,8)and b4.to_dict().get((0,8))==1 and all(m[0]==0 for m in b4.to_dict()if m[1]==8)
    den=polynomial(positive['denominator']);assert all(m[1]==0 for m in den.to_dict());remaining=[]
    for f,e in positive['denominator_factors']:
        p=polynomial(f)
        if f=='h - 1':assert int(e)==9;continue
        assert int(e)==1 and p.degrees()[1]==0;remaining.append(p)
    assert sorted(int(f.degrees()[0])for f in remaining)==[4,8,32,34]
    delta=K.native.polynomial_one
    for f in remaining:delta*=f
    assert delta.degrees()==(78,0)
    # Conjugate-transpose gives the second functional at the same point.
    # Formal Gaussian conjugation fixes the table and the real parent planes;
    # conj(R)^T=R, verified by the fresh actual pole/source audit.
    assert po['Gaussian_conjugation_transposes_all6_actual_relations']
    for c in charts.values():assert c['all_original_nil_and_three_plane_kernel_products_exact']
    pins=['code/first_I_diagonal_remaining_rational_nil_mixed_tensor.py','code/first_I_diagonal_remaining_rational_nil_mixed_witnesses.py','code/first_I_diagonal_remaining_rational_nil_mixed_norm_probe.py','code/first_I_diagonal_remaining_rational_nil_pairing_cover_probe.py','code/first_I_diagonal_remaining_rational_nil_pairing_poles.py','code/first_I_diagonal_quadratic_mixed_basis.py','code/first_I_diagonal_quadratic_monogenic_algebra.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py','code/first_I_diagonal_L_zero_remaining_cubic_tensor.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_primitive_tower_rows.py','code/first_I_mixed_quartic_finite_norm.py','code/exact_gaussian_multivariate_function.py','research_inputs/first_I_diagonal_quadratic_nil_plane_candidate_input.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research/proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex']
    out={'status':'REMAINING_MARKER_TWO_ACTUAL_PERFECT_PAIRINGS_WITH_AT_MOST624_EXCEPTIONS_IN_EXPLICIT_COEFFICIENT_CHART_COMPLETE','base_domain':'n=h+1+h^-1,t=u+u^-1;h(h2-1)u(u4-1)LMH E F!=0','E':str(E.real),'F':str(F.real),'fresh_two_original_four_plane_and_intrinsic_pairing_charts':charts,'two_actual_quartic_pairing_QQ_norms':norms,'all_actual_poles_and_Gaussian_transpose':po,'positive_Bezout_cover':positive,'finite_exception_set':{'exact_definition':'B4(h,u)=B22(h,u)=0, inside the stated actual coefficient chart','delta78':str(delta),'delta_factor_degrees':[4,8,32,34],'h1_already_excluded':True,'h_root_bound':78,'u_degree_and_monicity':8,'coefficient_pair_bound':624},'both_pairings_at_same_point':'Lminus=conj(Lplus)^T lies in the original E2 functional space since conj(R)^T=R. Its kernels are the swapped real parent planes. Its pairing determinant is conj(det Aplus); the QQ norm makes both determinants units. No reciprocal-u open condition is silently omitted.','classification_scope':'This closes the two-perfect-pairing obligation outside a concrete finite coefficient subset of the chart. It does not supply the still-required nil and parent-plane rank lower bounds or AS sufficiency there.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The actual coefficient chart boundaries E0/F0 remain outside this theorem.','The at most624 pairs are not asserted non-AS or actual pairing failures; they are the common zero set of two chosen sufficient witnesses.','Remaining rank conditions, original candidate exhaustion, other forms and global AS4 remainOPEN.']}
    assert time.monotonic()-start<600;signal.alarm(0);print('PASS remaining-marker actual pairings outside explicit finite624 set','seconds',time.monotonic()-start,flush=True);return clean(out)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'finite pairing obstruction certificate mismatch'
