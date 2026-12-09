#!/usr/bin/env python3
"""Closed projective degenerations of the actual h=i conic cover.

120s/2GiB, original native parameter degree100 gates are unchanged.
This computation makes no new Koszul or AS assertion.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT,archive
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from first_I_hi_native_quotient import Arithmetic,gaussian_poly,determinant,encode_field,encode_polynomial
from first_I_hi_quartic_coefficient_algebra import decode_basis
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    T,S,U,V,L=sp.symbols('T S U V L');B=GaussianMultivariateFunctionField(T);parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz')
    q=[{tuple(r['monomial'][:2]):gaussian_poly(B,r['coefficient'])for r in table}for table in parent['all_closed_conic_cover']['conics_monomial_coefficient_tables']]
    A=Arithmetic(B,decode_basis(B,parent['generic_native_Groebner_basis']));standard=A.standard_monomials();assert len(standard)==4
    homogeneous=lambda p,d:sum(B.to_sympy(c)*S**m[0]*U**m[1]*V**(d-sum(m))for m,c in p.items())
    Q=[sp.expand(homogeneous(f,2))for f in q]
    rv=sp.resultant(Q[0].subs({U:1,V:0}),Q[1].subs({U:1,V:0}),S)
    rs=sp.resultant(Q[0].subs({S:0,V:1}),Q[1].subs({S:0,V:1}),U)
    mats=[sp.hessian(f,(S,U,V))/2 for f in Q];pencil=sp.Poly(sp.expand((mats[0]+L*mats[1]).det()),L,domain=sp.QQ_I.frac_field(T));disc=sp.discriminant(pencil.as_expr(),L)
    def norm(f):
        columns=[A.normal_form(A.multiply(f,{m:B.one}))[0]for m in standard]
        return determinant(B,[[col.get(m,B.zero)for col in columns]for m in standard])
    powers=[A.constant(1)]
    for k in range(1,5):powers.append(A.normal_form(A.multiply(powers[-1],{(1,0):B.one}))[0])
    K=[[powers[j].get(m,B.zero)for j in range(4)]for m in standard];kdet=determinant(B,K)
    from first_I_hi_native_quotient import solve
    recurrence=solve(B,K,[powers[4].get(m,B.zero)for m in standard]);X=sp.Symbol('X');chi=X**4-sum(B.to_sympy(c)*X**j for j,c in enumerate(recurrence));chdisc=sp.discriminant(chi,X)
    assert all(sum((a*b for a,b in zip(row,recurrence)),B.zero)==powers[4].get(m,B.zero)for row,m in zip(K,standard))
    p,ps,pu=linear_frame(B);C0,W0,R0=tensor(B,p);Cs,Ws,Rs=tensor(B,[a+b for a,b in zip(p,ps)]);Cu,Wu,Ru=tensor(B,[a+b for a,b in zip(p,pu)])
    C=[[{m:c for m,c in[((0,0),a),((1,0),b-a),((0,1),c-a)]if c}for a,b,c in zip(ar,br,cr)]for ar,br,cr in zip(C0,Cs,Cu)]
    @functools.lru_cache(None)
    def pf(indices):
        if not indices:return A.constant(1)
        return A.sum(A.scale(A.multiply(C[indices[0]][indices[j]],pf(indices[1:j]+indices[j+1:])),(-1 if j%2==0 else 1))for j in range(1,len(indices)))
    P=pf(tuple(range(6)));np=norm(P);ns=norm({(1,0):B.one})
    jac=A.sub(A.multiply(A.derivative(q[0],0),A.derivative(q[1],1)),A.multiply(A.derivative(q[0],1),A.derivative(q[1],0)));nj=norm(jac)
    assert B(rs)==B(rv)*ns
    rP=sp.cancel(rv**3*B.to_sympy(np));assert B(rP)==B(rv)**3*np
    def record(expr):
        expr=sp.cancel(expr);a,b=sp.fraction(expr)
        assert max(sp.Poly(a,T).degree(),sp.Poly(b,T).degree())<=100
        return {'expression':str(expr),'factorization':str(sp.factor(expr,extension=sp.I)),'native':encode_field(B(expr))}
    report={'status':'HI_CLOSED_PROJECTIVE_DEGENERATION_AND_PFAFFIAN_RESULTANT_DISCOVERY','chart_V_resultant':record(rv),'chart_S_resultant':record(rs),'pencil_cubic':str(sp.factor(pencil.as_expr(),extension=sp.I)),'pencil_discriminant':record(disc),'affine_S_norm':record(B.to_sympy(ns)),'affine_Jacobian_norm':record(B.to_sympy(nj)),'affine_main_P_norm':record(B.to_sympy(np)),'projective_main_P_resultant':record(rP),'actual_homogeneous_main_P':encode_polynomial(P),'marked_S_Krylov_determinant':record(B.to_sympy(kdet)),'marked_S_primitive_quartic_coefficients':[encode_field(-c)for c in recurrence]+[encode_field(B.one)],'marked_S_primitive_quartic_discriminant':record(chdisc),'limits':['Positive proof/independent replay of projective resultant is not yet adopted.','No new closed AS sufficiency is inferred.']}
    for k in ['chart_V_resultant','chart_S_resultant','pencil_discriminant','affine_main_P_norm','projective_main_P_resultant']:print(k,report[k]['factorization'],flush=True)
    signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    result=compute();out=ROOT/'work/first_I_hi_closed_discriminants.json';assert not out.exists();out.write_text(json.dumps(result,indent=2)+'\n')
