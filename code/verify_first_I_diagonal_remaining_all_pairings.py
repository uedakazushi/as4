#!/usr/bin/env python3
"""Whole actual mixed-chart two-pairing obligation; no AS claim.

The third actual functional and its norm are fresh. The former finite
residue is eliminated by an explicitly indexed rational312 minor whose
integer clearing has a46556bit determinant bound and nonzero mod1009.
100degree coordinates,1600degree scalar formulas,120s/600s/2GiB.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_pairing_mixed_row import run as mixed
from first_I_diagonal_remaining_rational_nil_mixed_norm_probe import run as norm
from first_I_diagonal_remaining_rational_nil_pairing_finite_algebra_probe import run as finite
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import CERT as PREVIOUS,clean
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_remaining_all_pairings_in_actual_mixed_chart.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);old=archive(PREVIOUS)
    for p,sha in old['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
    third=mixed(1);signal.alarm(120);nr=norm('pair',4);signal.alarm(120);ff=finite(exact=True,fixed=old,third=nr);assert ff['rank']==312 and ff['top_rank_square_minor_modp']==79;assert ff['exact_rational_minor']['integer_minor_modp']==765 and ff['exact_rational_minor']['integer_determinant_Hadamard_bit_bound']==46556
    h,u=sp.symbols('h u');K=ScalarField(h,u);hh,uu=K(h),K(u);n=hh+1+1/hh;t=uu+1/uu;T=t*t;L=n+1-T;M=(n-1)**2-T;H=T*T+(n*n-3*n-8)*T+(n-5)**2*(n+1);E=K(sp.sympify(old['E'].replace('^','**')));F=K(sp.sympify(old['F'].replace('^','**')));domain=hh*(hh*hh-1)*uu*(uu**4-1)*L*M*H*E*F;support=domain.real*domain.den*hh.real*uu.real;factors=set()
    def supported(p):
        g=p.gcd(support);assert g and (p//g).total_degree()==0,str(p)
    def scalar(c):
        pol=lambda data:K.context.from_dict({tuple(m):fmpq(v)for m,v in data});den=pol(c['den']);unit,fac=den.factor();rebuilt=K.native.polynomial_one*unit
        for f,e in fac:rebuilt*=f**int(e);supported(f);factors.add(str(f))
        assert rebuilt==den
    def walk(x):
        if isinstance(x,dict)and'real'in x:scalar(x)
        else:
            for y in x:walk(y)
    for key in['functional','L','pairing']:walk(third[key])
    primitive=None
    for record in nr['factorizations']:
        if record['name']=='norm_QQ_primitive_numerator':primitive=record;continue
        for f in record.get('factors',[]):supported(K.native(sp.sympify(f['polynomial'].replace('^','**'))).real)
    assert primitive and len(primitive['factors'])==1 and primitive['factors'][0]['powers']==2 and primitive['factors'][0]['degrees']==[22,24]
    pins=['code/first_I_diagonal_remaining_rational_nil_pairing_mixed_row.py','code/first_I_diagonal_remaining_rational_nil_pairing_finite_algebra_probe.py','code/verify_first_I_diagonal_remaining_finite_pairing_obstruction.py',PREVIOUS,'research/proofs/FIRST_I_DIAGONAL_REMAINING_FINITE_PAIRING_OBSTRUCTION.tex']
    out={'status':'WHOLE_ACTUAL_MIXED_COEFFICIENT_CHART_TWO_PERFECT_PAIRING_OBLIGATION_COMPLETE_NO_AS_SUFFICIENCY_CLAIM','base':old['base_domain'],'previous_finite_reduction':{'certificate':PREVIOUS,'sha256':hashlib.sha256((ROOT/PREVIOUS).read_bytes()).hexdigest()},'third_original_functional_and_exact_kernel_products':third,'third_actual_quartic_QQ_pairing_norm':nr,'third_actual_pole_support':sorted(factors),'finite_residue_positive_rational_multiplication_minor':ff,'all_closed_cover_logic':'The previous positive Bezout places a common zero of B4,B22 over delta78, since h!=1. In the finite-free algebra QQ[h,v]/(monicdelta78,B4),v=u2,312 selected rational multiplication columns of B22 and the third factor form a basis. Their rational determinant is nonzero because every denominator survives p1009 and the cleared integer minor is765 mod1009. Thus 1 is a positive indexed Cramer combination of those ideal generators, so the common zero is impossible. No arbitrary characteristic-p zero-set lifting is used.','two_functionals':'The formal Gaussian conjugate-transpose construction in the previous theorem supplies the second functional at the same closed point. The Gaussian QQ norm makes both determinants units.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The two-perfect-pairing obligation is now complete on the actual mixed chart, including the former at most624 pairs.','Nil rank3, four-plane rank5, E0/F0 boundaries and AS sufficiency there are separate obligations.','Original candidate exhaustion, other forms and completeAS4 remainOPEN.']}
    assert time.monotonic()-start<600;signal.alarm(0);print('PASS whole actual mixed-chart remaining-marker two-perfect-pairing obligation','seconds',time.monotonic()-start,flush=True);return clean(out)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'whole mixed-chart pairing certificate mismatch'
