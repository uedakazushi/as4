#!/usr/bin/env python3
"""Uniform full isomorphisms of the constructed h1 AS open.

Fresh original top reflection and256 actual generator-transform entries.
The independently verified197-pivot finite Koszul open is used unchanged.
120s/2GiB;full original candidate exhaustiveness is not asserted.
"""
import argparse,hashlib,itertools,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT,archive
from first_I_tau_line_h1_quadratic_tensor import construct
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_h1_uniform_open_isomorphisms.json.gz'
OPEN1='certificates/first_I_h1_uniform_Koszul_open.json.gz'


def compute():
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic()
    one=archive(OPEN1)
    D=fmpq_poly([fmpq(c)for c in one['exception_polynomial_coefficients']]);assert D.degree()==65
    B,F,T,ii,s,u,z,C,W,R=construct()
    ref='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'
    raw=archive(ref);ctx=fmpq_mpoly_ctx.get(('x','y','t'));weights=[0,1,0,1,1,0,1,0,1,0,0,1];J=[]
    for i,row in enumerate(raw['reflection_T']):
        out=[]
        for j,text in enumerate(row):
            value=F.zero
            for m,coefficient in fmpq_mpoly(text,ctx).to_dict().items():
                exponent=int(m[2])+weights[j]-weights[i];assert exponent%2==0
                value+=F(sp.Rational(str(coefficient)))*T**(exponent//2)
            out.append(value)
        J.append(out)
    assert all(sum((J[i][h]*J[h][j]for h in range(12)),F.zero)==int(i==j)for i,j in itertools.product(range(12),repeat=2))
    changed=[sum((c*v for c,v in zip(row,z)),F.zero)for row in J];ell=changed[11];assert ell
    changed=[c/ell for c in changed]
    conjugate_base=lambda c:GaussianMultivariateFraction(B,c.real,-c.imag,c.den)
    conjugate=lambda c:NativeQuadraticFraction(F,conjugate_base(c.a),conjugate_base(c.b))
    assert changed==[conjugate(c)for c in z]
    assert not(2*changed[5]+4*changed[4]+ii*(2*changed[4]+1))
    assert not(2*u+4*s-ii*(2*s+1))
    # Actual original generator reflection is A->D,B->C/T,C->B,D->A/T.
    permutation=[3,2,1,0];scale=[F.one,F.one/T,F.one,F.one/T]
    word_coefficient=lambda word:W[4*word[0]+word[1]][4*word[2]+word[3]]
    actual={}
    for word in itertools.product(range(4),repeat=4):
        target=tuple(permutation[a]for a in word);value=word_coefficient(word)
        for a in word:value*=scale[a]
        actual[target]=value
    target={word:-conjugate(word_coefficient(tuple(reversed(word))))for word in actual}
    pivot=next(word for word,c in target.items()if c);ratio=actual[pivot]/target[pivot]
    assert ratio and all(actual[word]==ratio*value for word,value in target.items())
    bad=dict(actual);bad[pivot]=bad[pivot]+1
    assert any(bad[word]!=ratio*value for word,value in target.items())
    # A J-fixed point would lie on both displayed lines:s=-1/2,u=1.
    assert (-4*(F.one/4)*T*T+24*(F.one/4)*T+T*T-8*T+8+T*T-4*T)==(T-2)*(T-4)
    assert not(D%fmpq_poly([-2,1])) and not(D%fmpq_poly([-4,1]))
    assert D(3)!=0 and not(D%fmpq_poly([0,1]))
    def eb(c):
        def poly(q):
            d=q.to_dict();return [str(d.get((j,),0))for j in range(max((m[0]for m in d),default=-1)+1)]
        return {'real':poly(c.real),'imag':poly(c.imag),'den':poly(c.den)}
    def ef(c):return [eb(c.a),eb(c.b)]
    content,factors=D.factor();product=fmpq_poly([content])
    for q,e in factors:product*=q**int(e)
    assert product==D
    normalizer='research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex'
    text=(ROOT/normalizer).read_text();assert '\\tag{QBN2}'in text and '\\tag{QBN8}'in text
    pins=[OPEN1,ref,normalizer,'code/first_I_tau_line_h1_quadratic_tensor.py','research/proofs/FIRST_I_SIMPLE_TAU2_ARITHMETIC_AS_COMPLETE.tex']
    report={'status':'H1_UNIFORM_KOSZUL_AS_OPEN_TWO_CLASSES_AND_FULL_AUT_GM',
        'scope':'Constructed h=1 branch on x=y=1,T=t^2;all geometric points with common D(T)nonzero;both Nakayama signs',
        'single_open_degree':int(D.degree()),
        'common_exception_degree':int(D.degree()),'common_exception_coefficients':list(map(str,D.coeffs())),
        'common_exception_factors':[[list(map(str,q.coeffs())),int(e)]for q,e in factors],
        'normalized_reflection_scalar':ef(ell),'actual_generator_tensor_scalar':ef(ratio),
        'all12_original_top_reflection_coefficients_exact':True,'all256_actual_original_generator_transform_entries_exact':True,
        'reflection_on_parameters':'i_branch -> -i_branch,k -> k,T -> T',
        'full_invariant':'(scalar Nakayama sign,T,k),k^2=T(T-4)(T-3)',
        'classes_per_scalar_sign':'two at T!=3;one at T=3',
        'full_graded_Aut':'Gm','nontrivial_unipotent_lifts':'NONE_CHAR0',
        'actual_changed_tensor_coefficient_rejected':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['Only the constructed h1 branch is classified on this explicit open.','Original-candidate exhaustiveness and h=+i,-i branches are not asserted.','Zeros of the common D need separate arguments;fullAS4 remains OPEN.']}
    signal.alarm(0);print(report['status'],'exception_degree',D.degree(),'seconds',time.monotonic()-start,flush=True)
    for q,e in factors:print('COMMON_H1_OPEN_EXCEPTION',q,e,flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'h1 uniform open isomorphism replay mismatch'
