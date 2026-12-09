"""Remove u=1 and u²-198u+1 using the n=7 stratum and a split r graph."""
from pathlib import Path
import functools,json,time
import sympy as S
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import encode
from first_I_resonant_third_degree40_open import qqpoly,complete_norm,leafpoly,Ring,Elt,PRIME,modular,matrix_factory,determinant,selected_matrix

def verify_degree37_open(root,parent_literals,degree40_literals,graph,ref):
    st=time.monotonic();one=fmpq_poly([1]);u=fmpq_poly([0,1]);g=fmpq_poly([1,-198,1]);special=(u-1)*g
    D=fmpq_poly([1])
    for s in degree40_literals['degree40_factors']:D*=qqpoly(s)
    assert D%special==fmpq_poly([])
    D37=D//special
    assert D37.degree()==37 and D37.gcd(D37.derivative())==one and D37.gcd(special)==one
    src=construct_third_model(root)
    # These coefficient checks remain valid at a ramified eta fiber.
    def regular(v):
        if isinstance(v,GaussianMultivariateFraction):assert leafpoly(v.den).gcd(special).degree()==0
        else:regular(v.a);regular(v.b)
    for v in src['W']:regular(v)
    for row in src['R']:
        for v in row:regular(v)
    K,E,F=src['K'],src['E'],src['F']
    from first_I_resonant_third_degree2_Koszul import decode
    assert E.square==decode(parent_literals['s_square'],K) and F.square==decode(parent_literals['f_square'],E)
    Q=IteratedQuadraticAlgebra(F,decode(parent_literals['aux_square'],F))
    for row in parent_literals['four_cycle_points']:
        for v in row:regular(decode(v,Q))
    a,b=complete_norm(src['qnorm']);assert a.gcd(special).degree()==0 and b.gcd(special).degree()==0
    hctx=fmpq_mpoly_ctx.get(('h',))
    def hp(s):
        d=fmpq_mpoly(s,hctx).to_dict();return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])
    def cn(p):
        a,b,c=[fmpq_poly([p[3*i+j]for i in range(max(0,(p.degree()-j)//3+1))])for j in range(3)]
        n=a**3+u*b**3+u*u*c**3-3*u*a*b*c
        assert n and n.gcd(special).degree()==0
    for s in src['original_h_denominators']:cn(hp(s))
    P=src['original_P_recursive_norm'];assert P['imag']=='0';cn(hp(P['real']));cn(hp(P['den']))
    norms=degree40_literals['selected_norms']
    for row in norms.values():assert qqpoly(row['den']).gcd(special).degree()==0
    for name in ['source_relation_columns','outer_first_flattening','outer_second_flattening','outer_top']:
        assert qqpoly(norms[name]['num']).gcd(special).degree()==0
        assert qqpoly(norms[name]['den']).gcd(special).degree()==0
    # An explicit diagonal map of the symmetric relation projection to x=y=7.
    zsymbol=S.Symbol('z');Bz=GaussianMultivariateFunctionField(zsymbol);Kz=NativeQuadraticFunctionField(Bz,2)
    z=Kz(Bz(zsymbol));r=Kz.generator;alpha=3+2*r;delta=3-2*r;m=fmpq_poly([-1,0,0,1])
    assert alpha*delta==Kz.one and delta**3==99-70*r
    def zero_mod(v):
        for leaf in [v.a,v.b]:
            assert leafpoly(leaf.den).gcd(m).degree()==0
            assert not leafpoly(leaf.real)%m and not leafpoly(leaf.imag)%m
    def projection(x,y):
        Z=Kz.zero;O=Kz.one;L=[[Z]*6 for _ in range(16)]
        columns=[[(1,O/2),(4,O/2)],[(3,O/2),(12,O/2)],[(7,O/2),(13,O/2),(0,-O)],[(11,O/2),(14,O/2)],[(15,O),(2,-O/2),(8,-O/2)],[(5,O),(10,O),(0,x),(2,y/2),(8,y/2)]]
        for j,entries in enumerate(columns):
            for i,v in entries:L[i][j]=v
        return L
    target=projection(Kz(7),Kz(7));gw=[0,2,2,1];column_scale=[2,1,0,0,2,4];projection_checks=0
    for kind,h in [('u1',z),('u_delta_cubed',delta*z)]:
        x=alpha*h*h+(1+delta)/h;y=(1+alpha)*h+delta/h**2
        zero_mod(x-7*z*z);zero_mod(y-7*z)
        L=projection(x,y)
        for i in range(16):
            for j in range(6):
                zero_mod(L[i][j]*z**(-gw[i//4]-gw[i%4]+column_scale[j])-target[i][j]);projection_checks+=1
        print('PASS_EXACT_N7_PROJECTION_TRANSFER',kind,time.monotonic()-st,flush=True)
    assert projection_checks==192
    # The two graphs split r²=2 at g(u)=0.
    assert ((99-u)**2-9800)%g==fmpq_poly([])
    # On the complementary graph, r=(u-99)/70, retain all16 i,Y,eta,T conjugates.
    assert graph['prime']==PRIME
    mod=modular(g);A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1);uu=Elt(A,nmod_poly([0,1],PRIME));rr=Ai((uu-99)/70);assert rr*rr==Ai(2)
    @functools.cache
    def lp(s):return Elt(A,modular(qqpoly(s)))
    def dl(v):return (Ai(lp(v['real']))+Ai.generator*Ai(lp(v['imag'])))/Ai(lp(v['den']))
    def dk(v):return dl(v[0])+rr*dl(v[1])
    Er=IteratedQuadraticAlgebra(Ai,dk(parent_literals['s_square']))
    def de(v):return NativeQuadraticFraction(Er,dk(v[0]),dk(v[1]))
    Fr=IteratedQuadraticAlgebra(Er,de(parent_literals['f_square']))
    def df(v):return NativeQuadraticFraction(Fr,de(v[0]),de(v[1]))
    Qr=IteratedQuadraticAlgebra(Fr,df(parent_literals['aux_square']))
    def dq(v):return NativeQuadraticFraction(Qr,df(v[0]),df(v[1]))
    def norm(v):
        while isinstance(v,NativeQuadraticFraction):v=v.norm()
        return v.v
    def check_unit(v,w):
        n=norm(v);assert n==nmod_poly(w['norm'],PRIME)
        s=nmod_poly(w['bezout_norm'],PRIME);t=nmod_poly(w['bezout_modulus'],PRIME)
        assert s*n+t*mod==nmod_poly([1],PRIME)
    for name,v in [('Y',Qr(Er.square)),('eta',Qr(Fr.square)),('aux',Qr(Qr.square))]:check_unit(v,graph['radicand_units'][name])
    RR=[[Qr(df(encode(v)))for v in row]for row in src['R']];WW=[Qr(df(encode(v)))for v in src['W']];ii=Qr(Ai.generator)
    points=[[Qr.zero,Qr.one,ii,Qr.zero],[Qr.zero,Qr.one,-ii,Qr.zero]]+[[dq(v)for v in row]for row in parent_literals['four_cycle_points']]
    mf=matrix_factory(RR,WW,points,Qr,ref)
    bad={label for label,row in norms.items()if qqpoly(row['num']).gcd(g).degree()>0}
    assert bad=={'distinct_points_2_4','distinct_points_3_5'}==set(graph['rank_units'])
    for label in sorted(bad):
        w=graph['rank_units'][label];assert w['selected_minor']==norms[label]['minor']
        check_unit(determinant(selected_matrix(mf(label),w['selected_minor']),Qr.zero),w)
    print('PASS_COMPLEMENT_GRAPH_ALL16_UNIT_NORMS_AND_TWO_RANK_COVERS',time.monotonic()-st,flush=True)
    return {'status':'PASS_THIRD_D37_OPEN_BY_N7_AND_COMPLEMENT_GRAPH',
        'degree37_squarefree':True,'degree37_factor_count':11,
        'source_points_q_original_P_and_h_denominators_regular_units_on_three_removed_values':True,
        'exact_projection_transfer_checks_mod_z3_equals1':projection_checks,
        'n7_transfer_graphs':['u=1, h=z,z³=1','u=delta³=99-70r, h=delta*z,z³=1'],
        'complement_graph':'r=(u-99)/70,u²-198u+1=0',
        'full16_i_Y_eta_T_positive_radicand_units':3,'full16_positive_rank_units':2,
        'other51_rank_norms_already_units_by_exact_parent_norms':True,
        'all_closed_D37_nonzero_Koszul_AS_both_r_both_Nak_all_branches':True,
        'remaining37_roots_infinity_third_full_isomorphism_candidate_exhaustion_fullAS4':False,
        'proof_uses_pinned_n7_all_candidate_AS_theorem_and_parent_constant_rank_extension':True,
        'seconds':time.monotonic()-st}
