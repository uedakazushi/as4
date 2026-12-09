#!/usr/bin/env python3
"""Actual hi coefficient curve:node projection to a genus2 quadratic field.

120s/2GiB,original polynomial degrees8 and native parameterdegree100,
40000bit coefficient gates;no Koszul conclusion is inferred.
"""
import json,resource,signal,time
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_projective_conics import compute as conics
from first_I_hi_native_quotient import field_bounds,encode_field


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));source=conics();signal.alarm(max(1,int(120-(time.monotonic()-start))));assert json.loads(json.dumps(source))==archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz')['all_closed_conic_cover']
    T,S,U,r,z=sp.symbols('T S U r z');qs=[]
    for table in source['conics_monomial_coefficient_tables']:
        qs.append(sp.expand(sum(sum((sp.Rational(a)+sp.I*sp.Rational(b))*T**j for j,(a,b)in enumerate(c['coefficient']))*S**c['monomial'][0]*U**c['monomial'][1]for c in table)))
    D=sp.diff(qs[0],T);assert sp.expand(qs[0]-T*D+4*U**2)==0
    # Independent linear/quadratic Sylvester formula,not a guessed curve.
    q2=sp.Poly(qs[1],T);res=sp.expand(q2.nth(2)*16*U**4+q2.nth(1)*4*U**2*D+q2.nth(0)*D**2);assert sp.expand(sp.resultant(qs[0],qs[1],T)-res)==0
    F=sp.cancel(res/(4*(1+sp.I)*U**2));F=sp.Poly(F,S,U,domain=sp.QQ_I);assert F.total_degree()==4
    pS,pU=(1-sp.I)/2,-1-sp.I
    assert all(sp.expand(g.subs({S:pS,U:pU}))==0 for g in[F.as_expr(),sp.diff(F.as_expr(),S),sp.diff(F.as_expr(),U)])
    shifted=sp.Poly(sp.expand(F.as_expr().subs({S:pS+z,U:pU+r*z})),z,domain=sp.QQ_I.poly_ring(r));assert shifted.nth(0)==shifted.nth(1)==0 and shifted.degree()==4
    A,Bb,C=[sp.expand(shifted.nth(j))for j in[4,3,2]];assert sp.Poly(C,r).degree()==2 and sp.discriminant(C,r)!=0
    assert sp.gcd(sp.Poly(A,r,domain=sp.QQ_I),sp.Poly(Bb,r,domain=sp.QQ_I)).gcd(sp.Poly(C,r,domain=sp.QQ_I)).degree()==0
    Delta=sp.expand(Bb**2-4*A*C);expected=-384*(1+sp.I)*(r+2*sp.I)*(r+(1+7*sp.I)/4)*(r+(1+3*sp.I)/2)*(r**2+(1+3*sp.I)*r-2+5*sp.I/3);assert sp.expand(Delta-expected)==0
    dp=sp.Poly(Delta,r,domain=sp.QQ_I);assert dp.degree()==5 and dp.gcd(dp.diff()).degree()==0
    base=GaussianMultivariateFunctionField(r);K=NativeQuadraticFunctionField(base,base(Delta));root=K.generator;rr=K(base(r));zz=(-K(base(Bb))+root)/(2*K(base(A)));ss=K(base(pS))+zz;uu=K(base(pU))+rr*zz
    maxdegree=0
    def bounded(c):
        nonlocal maxdegree
        field_bounds(c.a);field_bounds(c.b);maxdegree=max(maxdegree,*(int(p.degrees()[0])for v in[c.a,c.b]for p in[v.real,v.imag,v.den]));return c
    for c in[zz,ss,uu]:bounded(c)
    dhat=bounded((-6+5*K(base(sp.I)))*ss**2+(3+9*K(base(sp.I)))*ss*uu+4*uu**2+(-5+K(base(sp.I)))*ss+3*K(base(sp.I))*uu-K(base(sp.Rational(1,2))));tt=bounded(4*uu**2/dhat)
    for table in source['conics_monomial_coefficient_tables']:
        total=K.zero
        for rec in table:
            coeff=K.zero
            for j,(a,b)in enumerate(rec['coefficient']):coeff=bounded(coeff+K(base(sp.Rational(a)+sp.I*sp.Rational(b)))*tt**j)
            term=bounded(coeff*ss**rec['monomial'][0]*uu**rec['monomial'][1]);total=bounded(total+term)
        assert not total,'actual original conic did not pullback to zero'
    assert bounded(2*K(base(A))*zz+K(base(Bb)))==root
    assert bounded((uu-K(base(pU)))/(ss-K(base(pS))))==rr
    # U=0 does not contain a dominant component of the original cover.
    ru=sp.resultant(qs[0].subs(U,0),qs[1].subs(U,0),S);assert ru!=0
    # The projection center corresponds to T=4 and is outside the allowed line.
    assert sp.expand(D.subs({S:pS,U:pU}))!=0
    assert sp.cancel((4*U**2/D).subs({S:pS,U:pU}))==4
    uinf=-sp.Rational(3,5)-6*sp.I/5
    assert sp.expand(F.as_expr().subs(S,pS)-(-24-32*sp.I)*(U-uinf)**2*(U-pU)**2)==0
    assert sp.cancel((4*U**2/D).subs({S:pS,U:uinf}))==6
    def enc(c):return[encode_field(c.a),encode_field(c.b)]
    result={'status':'HI_ACTUAL_GENERIC_QUARTIC_COVER_GEOMETRICALLY_INTEGRAL_GENUS2_BY_EXACT_NODE_PROJECTION','actual_plane_quartic':str(F.as_expr()),'exact_original_T_Sylvester_resultant':'4*(1+i)*U^2*F(S,U)','original_affine_Uzero_resultant':str(sp.factor(ru,extension=sp.I)),'ordinary_rational_node':[str(pS),str(pU)],'node_parameter_T':'4','quadratic_z_coefficients':[str(C),str(Bb),str(A)],'hyperelliptic_square_Delta':str(expected),'Delta_degree':5,'Delta_squarefree_over_Gaussian_field':True,'original_T_S_U_in_quadratic_field':{'T':enc(tt),'S':enc(ss),'U':enc(uu)},'direct_original_both_conic_pullbacks_zero':True,'direct_inverse_projection_and_y_identities_exact':True,'r_infinity_unique_allowed_point':{'T':'6','S':str(pS),'U':str(uinf),'AS_status':'not established by this coordinate computation'},'maximum_stored_native_parameterdegree':maxdegree,'generic_field_degree_over_QQi_T':4,'smooth_projective_normalization_genus':2,'limits':['Birational coordinates omit specific closed charts;they are not a uniform closed Koszul theorem.','The original all-closed conic cover and its full projective geometry are retained.','No original-candidate exhaustiveness or fullAS4 completeness.']}
    signal.alarm(0);print(result['status'],'maxdegree',maxdegree,'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    r=compute();out=ROOT/'work/first_I_hi_node_projection_native.json';assert not out.exists();out.write_text(json.dumps(r,indent=2)+'\n')
