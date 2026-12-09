"""Closed third-component P-unit classes: exact coordinate separation and elliptic quotient.

The accompanying proof handles normalization at nodes, extension of the actual
normalizer action, and the set-theoretic quotient. No scheme/stack assertion.
"""
from pathlib import Path
import json,time,functools
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,complete_norm,leafpoly
from first_I_resonant_third_all_finite_Punit_AS import separate_graphs
from first_I_resonant_third_degree2_Koszul import encode

def verify_closed_Punit_moduli(root,degree40):
    st=time.monotonic();src=construct_third_model(root)
    B,K,E,F,W,R=[src[k]for k in ['B','K','E','F','W','R']]
    C,P=compact_recovery(src);u=K(B(S.Symbol('u')));r=K.generator
    alpha,delta=3+2*r,3-2*r;c=25-35*r/2;b=delta**3;k=2*(1+alpha)
    assert E.square==k*u*(u*u+c*u+b) and c*c==25*b/2
    B4=qqpoly('u^4-120*u^3+270*u^2-120*u+1')
    B14=next(qqpoly(v)for v in degree40['degree40_factors']if qqpoly(v).degree()==14)
    U=qqpoly('u');allowed=U*B14;leaf_count=0
    def support(p,allowed):
        while p.degree()>0:
            common=p.gcd(allowed);assert common.degree()>0,('UNEXPECTED_SUPPORT',str(p));p=p//common
    def regular(v):
        nonlocal leaf_count
        if isinstance(v,GaussianMultivariateFraction):support(leafpoly(v.den),allowed);leaf_count+=1
        else:regular(v.a);regular(v.b)
    for v in W:regular(v)
    for row in R+C:
        for v in row:regular(v)
    regular(F.square)
    assert C[1][4]==F(1/u) and C[0][6]==F.generator/F(u)
    s=F(u*u)*C[0][5];assert not s.b
    assert F(u*u)*(C[0][4]-2*C[0][7])==F(u*(1+alpha)-delta)*s
    sn,sd=complete_norm(s);support(sn,U*B4);support(sd,B14)
    assert sn.gcd((U-1)*qqpoly('u^2-198*u+1')).degree()==0
    # Record the genuine S-zero exception rather than assuming this coordinate is a global unit.
    cases,graphs=separate_graphs(P,E.square)
    def inverse(p,g):
        gg,a,_=p.xgcd(g);assert gg.degree()==0 and gg[0];return(a/gg[0])%g
    def lf(v,g):
        assert not v.imag
        return(leafpoly(v.real)*inverse(leafpoly(v.den),g))%g
    def kval(v,rr,g):return(lf(v.a,g)+rr*lf(v.b,g))%g
    s_exceptions=[]
    for case in cases:
        g=qqpoly(case['factor']);rr=qqpoly(case['r_graph'])%g
        aa,bb=kval(s.a.a,rr,g),kval(s.a.b,rr,g)
        val=(aa*aa-kval(E.square,rr,g)*bb*bb)%g if case['Y_graph']is None else(aa+qqpoly(case['Y_graph'])*bb)%g
        if val.gcd(g).degree():s_exceptions.append(case['name'])
    assert s_exceptions==['quartic_critical_Yplus']
    cofs=[];norms=[]
    for i,j in [(0,2),(0,4)]:
        v=C[i][j]*F(u);assert not v.b
        cof=v.a.b;regular(cof);nn,dd=complete_norm(cof);support(dd,allowed)
        cofs.append(cof);norms.append(nn)
    g6=qqpoly('u^2-6*u+1');g34=qqpoly('u^2-34*u+1')
    gg=norms[0].gcd(norms[1]);expected=(g6*g34)**2
    assert gg/gg.leading_coefficient()==expected/expected.leading_coefficient()
    for formula in ['u^2-6*u+1','u^2-34*u+1']:
        g=qqpoly(formula);rr=-qqpoly(graphs[formula]['critical_r_graph'])%g
        assert any(kval(v,rr,g).gcd(g).degree()==0 for v in cofs)
        aa,bb=kval(F.square.a,rr,g),kval(F.square.b,rr,g)
        assert ((aa*aa-kval(E.square,rr,g)*bb*bb)%g).gcd(g).degree()==0
    # Primitive B14 model: eta-even W3/W1 recovers Y and eta-odd W2/W1 is zeta.
    lam=W[1];assert not lam.b
    wn2=W[2]/lam;assert not wn2.a and wn2.b
    beta=wn2.b;sqzeta=beta*beta*F.square
    wn3=W[3]/lam;assert not wn3.b
    for v in [(s/lam),wn3.a.b,F(sqzeta)]:
        nn,dd=complete_norm(v);assert nn.gcd(B14).degree()==0 and dd.gcd(B14).degree()==0
    for j,v in enumerate(W):
        parity=sum(t in [1,3]for t in [j//64,j//16%4,j//4%4,j%4])%2
        if parity:assert not v.b
        else:assert not v.a
    print('PASS_FRESH_ALL_CLOSED_COORDINATE_SEPARATION_RAW_NODES_AND_B14',time.monotonic()-st,flush=True)
    # Principal Pfaffian zeros are exactly the parent graph table, with no hidden factors.
    pn,pd=complete_norm(P);support(pn,B4*g6*g34*qqpoly('(u^2+6*u+1)*(u^2+34*u+1)'));support(pd,allowed)
    # Eta-zero locus and its two node preimages form one quotient point.
    en,ed=complete_norm(F.square)
    expected_eta=[(U,16),(U-1,4),(qqpoly('u^2-198*u+1'),2),(g6,2),(g34,2)]
    ep=fmpq_poly([1])
    for fac,power in expected_eta:ep*=fac**power
    assert en/en.leading_coefficient()==ep/ep.leading_coefficient();support(ed,B14)
    g=qqpoly('u^2-198*u+1');rr=qqpoly('(u-99)/70')%g
    aa,bb=kval(F.square.a,rr,g),kval(F.square.b,rr,g)
    assert ((aa*aa-kval(E.square,rr,g)*bb*bb)%g).gcd(g).degree()==0
    def evleaf(v,at):
        def pp(p):return sum((K(int(co.numerator))/int(co.denominator)*at**int(e[0])for e,co in p.to_dict().items()),K.zero)
        return(pp(v.real)+K(S.I)*pp(v.imag))/pp(v.den)
    def evK(v,at):return evleaf(v.a,at)+r*evleaf(v.b,at)
    def eta(at,yy):return evK(F.square.a,at)+yy*evK(F.square.b,at)
    az=10*(r-1);Yzero=-az
    assert not eta(K.one,Yzero) and eta(K.one,-Yzero)
    assert not eta(b,-b*Yzero) and eta(b,b*Yzero)
    # Actual parent reflection is the negative translation, not the opposite lift.
    tt=r/(2*delta**2);XX=(5/c)*(u+c+b/u);ZZ=E.generator*E(tt*(1-b/u**2))
    assert ZZ*ZZ==E(XX**3-10*XX**2+17*XX)
    ut=b/u;Yt=E.generator*E(-b/u**2)
    assert Yt*Yt==E(k*ut*(ut*ut+c*ut+b))
    assert (5/c)*(ut+c+b/ut)==XX and Yt*E(tt*(1-b/ut**2))==ZZ
    assert (5/c)*(1+c+b)==K(25) and tt*Yzero*(1-b)==-70*r
    images={}
    for formula,rec in graphs.items():
        g=qqpoly(formula);rr=qqpoly(rec['critical_r_graph'])%g
        dd=(3-2*rr)%g;bb=dd**3%g;cc=(25-35*rr/2)%g
        X=(5*inverse(cc,g)*(U+cc+bb*inverse(U,g)))%g
        if rec.get('critical_r_all_Y_Pzero'):
            assert X==fmpq_poly([9]);images[formula]=['9','both signs 6r'];continue
        yy=qqpoly(rec['critical_Pzero_Y_minus'])%g
        Z=(rr*inverse(2*dd**2,g)*yy*(1-bb*inverse(U*U,g)))%g
        if g.degree()==2:
            assert X==fmpq_poly([1]) and not(Z+2*rr)%g;images[formula]=['1','-2r']
        else:
            assert X==fmpq_poly([17]) and not(Z+34*rr)%g;images[formula]=['17','-34r']
    assert c*c-4*b and b
    print('PASS_FRESH_EXACT_QUOTIENT_FIVE_REMOVED_POINTS_AND_SINGLE_ETA_ZERO_ORBIT',time.monotonic()-st,flush=True)
    # r -> -r redundancy: exact original full tensor, with the h'=alpha*h diagonal gauge.
    au=alpha**3*u;cache={}
    @functools.cache
    def powau(e):return au**e
    def sl(v):
        key=(str(v.real),str(v.imag),str(v.den))
        if key not in cache:
            def pp(p):return sum((K(int(co.numerator))/int(co.denominator)*powau(int(e[0]))for e,co in p.to_dict().items()),K.zero)
            cache[key]=(pp(v.real)+K(S.I)*pp(v.imag))/pp(v.den)
        return cache[key]
    def sk(v):return sl(v.a)-r*sl(v.b)
    def se(v):return E(sk(v.a))+E.generator*E(alpha**4*sk(v.b))
    def sf(v):return F(se(v.a))+F.generator*F(se(v.b)/alpha)
    assert sk(E.square)==alpha**8*E.square and se(F.square)==E(F.square/alpha**2)
    seen={};gw=[0,2,2,1]
    for j,v in enumerate(W):
        key=json.dumps(encode(v))
        if key not in seen:seen[key]=sf(v)
        weight=sum(gw[t]for t in [j//64,j//16%4,j//4%4,j%4])
        assert seen[key]==v/F(alpha**weight)
    print('PASS_R_REDUNDANCY_FULL256_ORIGINAL_TENSOR',time.monotonic()-st,flush=True)
    return {'status':'PASS_THIRD_ALL_CLOSED_PUNIT_ELLIPTIC_CLASSES_AND_AUTOMORPHISM_AUDIT',
        'raw_denominator_leaf_checks':leaf_count,'raw_denominator_support_only_u_B14':True,
        'compact_C14_equals_1_over_u_and_C06_equals_eta_over_u':True,
        'node_marked_root_recovery_S_unit':True,'S_exception_on_Punit_graphs':s_exceptions,
        'two_eta_even_Y_coefficient_norm_gcd':'(u^2-6u+1)^2*(u^2-34u+1)^2',
        'Punit_complementary_r_Y_and_eta_units':True,'B14_W3_over_W1_Y_recovery_and_W2_over_W1_zeta_unit':True,
        'whole256_g_action_is_minus_eta_sign':True,'r_redundancy_whole256_diagonal_identity':True,
        'fixed_r_quotient':'Z^2=X^3-10X^2+17X','map_X':'5/c*(u+c+b/u)','map_Z':'r/(2delta^2)*Y*(1-b/u^2)',
        'removed_points':['infinity','(9,6r)','(9,-6r)','(1,-2r)','(17,-34r)'],
        'Pzero_graph_images':images,'exceptional_Aut_point':'(25,-70r)',
        'ordinary_full_graded_Aut':'Gm','exceptional_full_graded_Aut':'Gm x mu2',
        'set_of_isomorphism_classes_not_scheme_or_stack_identification':True,
        'uses_written_closed_normalization_injectivity_and_extension_proof':True,'seconds':time.monotonic()-st}
