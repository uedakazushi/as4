#!/usr/bin/env python3
"""Replay the complete quadratic scalar-pole intersections over QQ.

Leading-coefficient-zero fibres are checked in the ORIGINAL F, rather
than discarded merely because they occur in the theta norm.
"""
import argparse,json,math,time
from flint import fmpz_poly,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,Point

WITNESSES={('C1',15):(1009,769,602),('C1',38):(1009,867,703),
           ('C2',15):(1013,899,919),('C2',38):(1009,472,557)}

def parameters(pole):
    x=fmpz_poly([0,1])
    if pole=='C1':return -x*(x+3),2*(x**3+9*x*x+5*x+1),-16*x*(x+1)**2
    assert pole=='C2'
    return 2*x**3+7*x*x+2*x+1,-4*x*(7*x+3)*(x+1),32*x*x*(3*x+1)

def original_F(curve):
    ctx=fmpq_mpoly_ctx.get(('k','tau'))
    text=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1]
    return fmpq_mpoly(text,ctx)

def intersection(pole,curve):
    stored=next(r for r in archive('research_inputs/first_I_quadratic_scalar_pole_norms.json')if r['pole']==pole and r['original_curve']==curve)
    x=fmpz_poly([0,1]);zero=fmpz_poly([]);one=fmpz_poly([1]);a,b,c=parameters(pole)
    assert [list(map(int,q.coeffs()))for q in (a,b,c)]==[stored[q]for q in ('a','b','c')]
    F=original_F(curve);Dk,Dt=map(int,F.degrees());assert (Dk,Dt)==(stored['F_k_reciprocal_clear'],stored['F_tau_clear'])
    assert all(int(t.denominator)==1 for t in F.coeffs())
    # theta=a*tau, theta^2=-b*theta-a*c. Clear k and a first.
    powers=[(one,zero)]
    for j in range(Dt):
        u,v=powers[-1];powers.append((-a*c*v,u-b*v))
    r0=r1=zero
    for (i,j),coef in F.to_dict().items():
        h=int(coef)*x**(Dk-i)*a**(Dt-j);u,v=powers[j];r0+=h*u;r1+=h*v
    assert [list(map(int,q.coeffs()))for q in (r0,r1)]==stored['F_theta_remainder']
    norm=r0*r0-b*r0*r1+a*c*r1*r1
    assert list(map(int,norm.coeffs()))==stored['norm']
    content,fs=norm.factor();fs=list(fs)
    assert [(list(map(int,h.coeffs())),int(e))for h,e in fs]==[(v['polynomial'],v['multiplicity'])for v in stored['factors']]
    assert int(content)*math.prod((h**e for h,e in fs),start=one)==norm
    main=[h for h,e in fs if h.degree()>3];assert len(main)==1;g=main[0]
    assert g.gcd(g.derivative()).degree()==0 and g.gcd(a*r1).degree()==0
    # a=0: exclude k=0 by the inverse chart, and check the remaining fibres.
    valid_a=a
    while valid_a.degree()>0 and valid_a[0]==0:valid_a//=x
    assert valid_a.gcd(b).degree()==0
    degenerate=sum((int(coef)*x**(Dk-i)*(-c)**j*b**(Dt-j)for(i,j),coef in F.to_dict().items()),zero)
    assert valid_a.gcd(degenerate).degree()==0,'an actual a=0 intersection remains'
    for h,e in fs:
        if h==g:assert e==1;continue
        assert (x*(x-1)*(x+1)*a)%h==0,'unaccounted norm factor'
    return stored,-r0,a*r1,{'norm_degree':norm.degree(),'irreducible_field_degree':g.degree(),
        'exact_norm_and_full_factorization_replayed':True,'a_zero_fibres_original_F_gcd_one':True,
        'a_times_r1_unit_in_main_field':True,'other_support_only_k_zero_plus_minus_one_or_a_zero':True}

if __name__=='__main__':
    from first_I_unit_lift_probe import generate
    start=time.monotonic();out=[];scratch=ROOT/'work/first_I_quadratic_norm_replay'
    units=generate(scratch/'units')['S21_factors'];degrees=[]
    for pole in ('C1','C2'):
        for curve in (15,38):
            r,A,B,report=intersection(pole,curve);f=next(v for v in r['factors']if v['degree']>3)
            g=fmpz_poly(f['polynomial']);G=fmpq_poly(g)/g.leading_coefficient();h,ib,t=fmpq_poly(B).xgcd(G);assert h.degree()==0
            tau=(fmpq_poly(A)*ib/h[0])%G;x=fmpq_poly([0,1]);h,ik,t=x.xgcd(G);assert h.degree()==0;ik/=h[0]
            a,b,c=parameters(pole);assert not (fmpq_poly(a)*tau*tau+fmpq_poly(b)*tau+fmpq_poly(c))%G
            F=original_F(curve);zero=fmpq_poly([]);kp={a:ik**a%G for a,b in F.to_dict()};tp={b:tau**b%G for a,b in F.to_dict()}
            assert not sum((coef*kp[a]*tp[b]for(a,b),coef in F.to_dict().items()),zero)%G
            pp,kk,tt=WITNESSES[pole,curve];p=Point(kk,tt,pp);op=Point(pow(kk,-1,pp),tt,pp)
            assert int(g(kk))%pp==0 and int(B(kk))%pp and (int(A(kk))-tt*int(B(kk)))%pp==0
            for u in units:p.nonzero(u,'reflected_S21');op.nonzero(u,'original_S21')
            report.update(exact_original_F_and_quadratic_field_equalities=True,all_embeddings_original_and_reflected_S21=True,
                nonzero_witness={'prime':pp,'reflected_point':[kk,tt],'original_point':[op.k,tt]})
            degrees.append(g.degree());out.append(dict(pole=pole,curve=curve,**report))
    assert len(set(degrees))==4 and sum(degrees)==215
    result={'records':out,'all215_distinct_coefficient_pairs':True,'distinctness_reason':'Irreducible field polynomials have pairwise distinct degrees.'}
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print('PASS_ALL_FOUR_QUADRATIC_NORMS_AND_LEADING_DEGENERATE_FIBRES',time.monotonic()-start,flush=True)
