"""Primitive B14 chart with regular coefficient and auxiliary square-root generators."""
from pathlib import Path
import json,time,functools
from flint import fmpq_poly,nmod_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import decode,encode
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,complete_norm,leafpoly,Ring,Elt,PRIME,modular,matrix_factory,determinant,selected_matrix

def verify_degree13_open(root,parent,degree40,units):
    st=time.monotonic()
    g=next(qqpoly(s)for s in degree40['degree40_factors']if qqpoly(s).degree()==14)
    D=qqpoly('u*(u^4-120*u^3+270*u^2-120*u+1)*(u^2-6*u+1)*(u^2+6*u+1)*(u^2-34*u+1)*(u^2+34*u+1)')
    assert D.degree()==13 and D.gcd(D.derivative()).degree()==0 and D.gcd(g).degree()==0
    src=construct_third_model(root);B,K,E,F,W,R=[src[k]for k in ['B','K','E','F','W','R']]
    assert E.square==decode(parent['s_square'],K)and F.square==decode(parent['f_square'],E)
    lam=W[1];normalized=[];cache={}
    for v in W:
        key=json.dumps(encode(v))
        if key not in cache:
            cache[key]=v/lam
            assert cache[key]*lam==v
        normalized.append(cache[key])
    assert normalized[1]==F.one
    beta=normalized[2].b;assert beta
    sqeta=beta*beta*F.square;Fn=IteratedQuadraticAlgebra(E,sqeta)
    def phi(v):
        b=v.b/beta;assert b*beta==v.b
        return NativeQuadraticFraction(Fn,v.a,b)
    Wn=[phi(v)for v in normalized];Rn=[[phi(v/lam)for v in row]for row in R]
    proper=dict(src,F=Fn,W=Wn,R=Rn)
    C,P=compact_recovery(proper)
    def regular(v):
        if isinstance(v,GaussianMultivariateFraction):assert leafpoly(v.den).gcd(g).degree()==0
        else:regular(v.a);regular(v.b)
    for v in Wn:regular(v)
    for row in Rn+C:
        for v in row:regular(v)
    for v in [E.square,sqeta,P]:
        regular(v);a,b=complete_norm(v)
        assert a.gcd(g).degree()==0 and b.gcd(g).degree()==0
    print('PASS_FRESH_B14_PRIMITIVE_MODEL_AND_COMPACT_PRINCIPAL_PFAFFIAN_UNIT',time.monotonic()-st,flush=True)
    oldQsquare=phi(decode(parent['aux_square'],F));Qt=IteratedQuadraticAlgebra(Fn,oldQsquare)
    pp=[[NativeQuadraticFraction(Qt,phi(decode(v[0],F)),phi(decode(v[1],F)))for v in row]for row in parent['four_cycle_points']]
    normalized_points=[]
    for row in pp:
        scale=sum((c*v for c,v in zip([1,2,3,5],row)),Qt.zero)
        vv=[v/scale for v in row]
        assert all(a*scale==b for a,b in zip(vv,row))
        normalized_points.append(vv)
    gamma=normalized_points[0][1].b;assert gamma
    sqaux=gamma*gamma*Qt.square;Qn=IteratedQuadraticAlgebra(Fn,sqaux);points=[]
    for row in normalized_points:
        vv=[]
        for v in row:
            b=v.b/gamma;assert b*gamma==v.b
            regular(v.a);regular(b)
            vv.append(NativeQuadraticFraction(Qn,v.a,b))
        assert sum((c*v for c,v in zip([1,2,3,5],vv)),Qn.zero)==Qn.one
        points.append(vv)
    regular(sqaux);a,b=complete_norm(sqaux)
    assert a.gcd(g).degree()==0 and b.gcd(g).degree()==0
    print('PASS_FRESH_B14_ALL_FOUR_PROJECTIVE_POINTS_AND_NEW_AUXILIARY_UNIT',time.monotonic()-st,flush=True)
    assert units['prime']==PRIME
    gp=qqpoly(units['modulus_polynomial']);assert gp/gp.leading_coefficient()==g
    mod=modular(gp);assert mod.degree()==14
    A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1);Kr=IteratedQuadraticAlgebra(Ai,2)
    @functools.cache
    def lp(s):return Elt(A,modular(qqpoly(s)))
    def dec(v,Tower):
        if isinstance(v,dict):
            assert Tower is Ai
            return(Ai(lp(v['real']))+Ai.generator*Ai(lp(v['imag'])))/Ai(lp(v['den']))
        return NativeQuadraticFraction(Tower,dec(v[0],Tower.base),dec(v[1],Tower.base))
    Er=IteratedQuadraticAlgebra(Kr,dec(parent['s_square'],Kr));Fr=IteratedQuadraticAlgebra(Er,dec(encode(sqeta),Er));Qr=IteratedQuadraticAlgebra(Fr,dec(encode(sqaux),Fr))
    def norm(v):
        while isinstance(v,NativeQuadraticFraction):v=v.norm()
        return v.v
    def unit(v,w):
        n=norm(v);assert n==nmod_poly(w['norm'],PRIME)
        s=nmod_poly(w['bezout_norm'],PRIME);t=nmod_poly(w['bezout_modulus'],PRIME)
        assert s*n+t*mod==nmod_poly([1],PRIME)
    for name,v in [('Y',Qr(Er.square)),('eta',Qr(Fr.square)),('aux',Qr(Qr.square))]:unit(v,units['radicand_units'][name])
    rr=[[Qr(dec(encode(v),Fr))for v in row]for row in Rn];ww=[Qr(dec(encode(v),Fr))for v in Wn]
    ii=Qr(Ai.generator);point_rows=[[Qr.zero,Qr.one,ii,Qr.zero],[Qr.zero,Qr.one,-ii,Qr.zero]]+[[dec(encode(v),Qr)for v in row]for row in points]
    ref=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text());mf=matrix_factory(rr,ww,point_rows,Qr,ref)
    norms=degree40['selected_norms'];assert len(norms)==53 and set(norms)==set(units['ranks']);count=0;compressed=0
    for label,w in units['ranks'].items():
        assert w['original_selected_minor']==norms[label]['minor']
        rows=mf(label);rank=len(norms[label]['minor']['rows'])if'rows'in norms[label]['minor']else 1
        assert w['rank']==rank
        if 'left_integer_compression'in w:
            L,Cc=w['left_integer_compression'],w['right_integer_compression'];nr,nc=len(rows),len(rows[0])
            assert len(L)==rank and all(len(row)==nr for row in L)
            assert len(Cc)==nc and all(len(row)==rank for row in Cc)
            assert all(isinstance(v,int)for row in L+Cc for v in row)
            tmp=[[sum((c*rows[a][j]for a,c in enumerate(row)if c),Qr.zero)for j in range(nc)]for row in L]
            matrix=[[sum((tmp[i][j]*Cc[j][k]for j in range(nc)if Cc[j][k]),Qr.zero)for k in range(rank)]for i in range(rank)];compressed+=1
        else:matrix=selected_matrix(rows,norms[label]['minor'])
        unit(determinant(matrix,Qr.zero),w);count+=1
    assert count==53
    print('PASS_ALL53_B14_FULL32_UNIT_RANK_COVERS',time.monotonic()-st,flush=True)
    return {'status':'PASS_THIRD_DEGREE13_OPEN_BY_FULL_B14_PRIMITIVE_RESOLUTION',
        'D13_degree':13,'D13_factor_count':6,'D13_squarefree':True,
        'normalizing_top_word':1,'new_eta_generator_from_normalized_word':2,
        'all256_top_and192_relation_coefficients_and_compact_model_exact_regular_on_B14':True,
        'compact_principal_P_full16_norm_unit_at_all14_B14_values':True,
        'point_projective_linear_form':[1,2,3,5],'new_auxiliary_generator_from_first_point_coordinate':1,
        'new_eta_and_auxiliary_radicands_all_coefficients_regular_and_full_norms_unit':True,
        'all53_fixed_rank_norm_Bezout_covers_full32_conjugates':True,'compressed_minor_count':compressed,
        'generic_projective_tensor_and_both_field_generator_changes_exact':True,
        'all_closed_D13_nonzero_Koszul_AS_both_r_both_Nak_all_geometric_branches':True,
        'remaining13_roots_infinity_third_isomorphism_candidate_exhaustion_full_AS4_classification':False,
        'seconds':time.monotonic()-st}
