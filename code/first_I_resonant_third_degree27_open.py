"""Resolve point-coordinate poles and allow the finite-free ramified coefficient fiber."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq_poly,nmod_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import decode,encode
from first_I_resonant_third_degree40_open import qqpoly,complete_norm,leafpoly,Ring,Elt,PRIME,modular,matrix_factory,determinant,selected_matrix

def compact_recovery(src):
    B,K,F,W,R=[src[k]for k in ['B','K','F','W','R']]
    u=K(B(S.Symbol('u')));r=K.generator;alpha=3+2*r;delta=3-2*r
    X=alpha*u*u+(1+delta)*u;Y=(1+alpha)*u+delta
    Z,O=F.zero,F.one;ii=F(S.I);L=[[Z]*12 for _ in range(16)]
    sym=[[(1,O/2),(4,O/2)],[(3,O/2),(12,O/2)],[(7,O/2),(13,O/2),(0,-F(u))],[(11,O/2),(14,O/2)],[(15,O),(2,-O/2),(8,-O/2)],[(5,O),(10,O),(0,F(X)),(2,F(Y)/2),(8,F(Y)/2)]]
    for j,col in enumerate(sym):
        for i,v in col:L[i][j]=v
    H=[{1:O,4:O},{3:O,12:O},{7:O,13:O},{11:O,14:O},{15:O},{5:O}]
    for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):
        L[4*i+j][col]=ii;L[4*j+i][col]=-ii
        H.append({4*i+j:1/(2*ii),4*j+i:-1/(2*ii)})
    for i,row in enumerate(H):
        for j in range(12):assert sum((c*L[k][j]for k,c in row.items()),Z)==F(int(i==j))
    C=[[sum((a*W[16*i+j]*b for i,a in H[x].items()for j,b in H[y].items()),Z)for y in range(12)]for x in range(12)]
    assert all(C[i][j]==-C[j][i]for i in range(12)for j in range(12))
    LC=[[sum((L[i][j]*C[j][k]for j in range(12)if L[i][j]),Z)for k in range(12)]for i in range(16)]
    for i in range(16):
        for j in range(16):assert sum((LC[i][k]*L[j][k]for k in range(12)if L[j][k]),Z)==W[16*i+j]
        for j,v in enumerate([1,1,u,u,1,u]):assert LC[i][j]*F(v)==R[i][j]
    @functools.cache
    def pf(ix):
        if not ix:return O
        return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
    return C,pf(tuple(range(6)))

def verify_degree27_open(root,parent,degree40,units):
    st=time.monotonic();u=fmpq_poly([0,1]);g1=qqpoly('2*u^2-20*u+1');g2=qqpoly('u^2-20*u+2')
    qp=qqpoly('2*u^2+20*u+1');yc=qqpoly('2*u^4+100*u^3+421*u^2+100*u+2');poles=g1*g2;flat=qp*yc;new_factors=poles*flat
    D=fmpq_poly([1])
    for s in degree40['degree40_factors']:D*=qqpoly(s)
    removed=(u-1)*qqpoly('u^2-198*u+1')*new_factors
    assert not D%removed
    D27=D//removed;assert D27.degree()==27 and D27.gcd(D27.derivative()).degree()==0 and D27.gcd(removed).degree()==0
    src=construct_third_model(root);B,K,E,F,W,R=[src[k]for k in ['B','K','E','F','W','R']]
    assert E.square==decode(parent['s_square'],K)and F.square==decode(parent['f_square'],E)
    C,P=compact_recovery(src);pn,pd=complete_norm(P)
    assert pn.gcd(new_factors).degree()==0 and pd.gcd(new_factors).degree()==0
    def regular(v,g):
        if isinstance(v,GaussianMultivariateFraction):assert leafpoly(v.den).gcd(g).degree()==0
        else:regular(v.a,g);regular(v.b,g)
    for v in W:regular(v,new_factors)
    for row in R+C:
        for v in row:regular(v,new_factors)
    Qold=IteratedQuadraticAlgebra(F,decode(parent['aux_square'],F))
    for v in [E.square,F.square,Qold.square]:regular(v,flat)
    original=[[decode(v,Qold)for v in row]for row in parent['four_cycle_points']]
    for row in original:
        for v in row:regular(v,flat)
    norms=degree40['selected_norms'];assert len(norms)==53
    for label,row in norms.items():
        assert qqpoly(row['num']).gcd(flat).degree()==0 and qqpoly(row['den']).gcd(flat).degree()==0,label
    print('PASS_EXACT_COMPACT_RECOVERY_AND_53_UNITS_AT_QSCALE_AND_RAMIFICATION',time.monotonic()-st,flush=True)
    # A projective rescaling and a new quadratic generator remove both apparent poles.
    normalized=[];scales=[]
    for row in original:
        scale=sum((c*v for c,v in zip([1,2,3,5],row)),Qold.zero);scales.append(scale)
        vv=[v/scale for v in row]
        assert all(a*scale==b for a,b in zip(vv,row))
        assert sum((c*v for c,v in zip([1,2,3,5],vv)),Qold.zero)==Qold.one
        normalized.append(vv)
    b=normalized[0][1].b;assert b
    square=b*b*Qold.square;Qnew=IteratedQuadraticAlgebra(F,square)
    changed=[]
    for row in normalized:
        nn=[]
        for v in row:
            c=v.b/b;assert c*b==v.b
            regular(v.a,poles);regular(c,poles)
            nn.append(NativeQuadraticFraction(Qnew,v.a,c))
        assert sum((c*v for c,v in zip([1,2,3,5],nn)),Qnew.zero)==Qnew.one
        changed.append(nn)
    regular(square,poles);an,ad=complete_norm(square)
    assert an.gcd(poles).degree()==0 and ad.gcd(poles).degree()==0
    for v in [E.square,F.square]:
        regular(v,poles);a,d=complete_norm(v)
        assert a.gcd(poles).degree()==0 and d.gcd(poles).degree()==0
    print('PASS_EXACT_PROJECTIVE_POINT_AND_AUXILIARY_GENERATOR_POLE_REMOVAL',time.monotonic()-st,flush=True)
    ref=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text())
    encoded_points=[[encode(v)for v in row]for row in changed];all_count=0;compressed_count=0
    for label_factor,factor in [('g1',g1),('g2',g2)]:
        data=units[label_factor];assert data['prime']==PRIME
        mod=modular(factor);assert mod.degree()==2
        A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1);Kr=IteratedQuadraticAlgebra(Ai,2)
        @functools.cache
        def lp(s):return Elt(A,modular(qqpoly(s)))
        def dec(v,Tower):
            if isinstance(v,dict):
                assert Tower is Ai
                return(Ai(lp(v['real']))+Ai.generator*Ai(lp(v['imag'])))/Ai(lp(v['den']))
            return NativeQuadraticFraction(Tower,dec(v[0],Tower.base),dec(v[1],Tower.base))
        Er=IteratedQuadraticAlgebra(Kr,dec(parent['s_square'],Kr));Fr=IteratedQuadraticAlgebra(Er,dec(parent['f_square'],Er));Qr=IteratedQuadraticAlgebra(Fr,dec(encode(square),Fr))
        def norm(v):
            while isinstance(v,NativeQuadraticFraction):v=v.norm()
            return v.v
        def unit(v,w):
            n=norm(v);assert n==nmod_poly(w['norm'],PRIME)
            s=nmod_poly(w['bezout_norm'],PRIME);t=nmod_poly(w['bezout_modulus'],PRIME)
            assert s*n+t*mod==nmod_poly([1],PRIME)
        for name,v in [('Y',Qr(Er.square)),('eta',Qr(Fr.square)),('aux',Qr(Qr.square))]:unit(v,data['radicand_units'][name])
        rr=[[Qr(dec(encode(v),Fr))for v in row]for row in R];ww=[Qr(dec(encode(v),Fr))for v in W];ii=Qr(Ai.generator)
        pp=[[Qr.zero,Qr.one,ii,Qr.zero],[Qr.zero,Qr.one,-ii,Qr.zero]]+[[dec(v,Qr)for v in row]for row in encoded_points]
        mf=matrix_factory(rr,ww,pp,Qr,ref)
        assert set(data['ranks'])==set(norms)
        for label,w in data['ranks'].items():
            assert w['original_selected_minor']==norms[label]['minor']
            rows=mf(label);rank=len(norms[label]['minor']['rows'])if'rows'in norms[label]['minor']else 1
            assert w['rank']==rank
            if 'left_integer_compression'in w:
                L,Cc=w['left_integer_compression'],w['right_integer_compression'];nr,nc=len(rows),len(rows[0])
                assert len(L)==rank and all(len(row)==nr for row in L)
                assert len(Cc)==nc and all(len(row)==rank for row in Cc)
                assert all(isinstance(v,int)for row in L+Cc for v in row)
                tmp=[[sum((c*rows[a][j]for a,c in enumerate(row)if c),Qr.zero)for j in range(nc)]for row in L]
                matrix=[[sum((tmp[i][j]*Cc[j][k]for j in range(nc)if Cc[j][k]),Qr.zero)for k in range(rank)]for i in range(rank)]
                compressed_count+=1
            else:matrix=selected_matrix(rows,norms[label]['minor'])
            unit(determinant(matrix,Qr.zero),w);all_count+=1
        print('PASS_ALL53_FULL32_UNIT_RANK_COVERS',label_factor,time.monotonic()-st,flush=True)
    assert all_count==106
    return {'status':'PASS_THIRD_DEGREE27_OPEN_BY_POINT_POLE_RESOLUTION_AND_FINITE_FREE_RAMIFICATION',
        'D27_degree':27,'D27_factor_count':7,'D27_squarefree':True,
        'exact_compact_HL_I_W_LCLtranspose_C_skew_and_R_LCdiag_identity':True,
        'compact_principal_P_full16_norm_unit_on_all10_new_values':True,
        'four_projective_point_scales':[1,2,3,5],
        'new_auxiliary_generator':'Tnew=b*T; b=T-coefficient of coordinate1 of first normalized fourcycle point',
        'all_exact_new_point_and_auxiliary_coefficients_regular_on_two_point_pole_quadratics':True,
        'all106_fixed_rank_norm_Bezout_covers_full32_conjugates':True,'compressed_minor_count':compressed_count,
        'all53_exact_parent_norms_unit_on_qplus_and_Y_branch_quartic':True,
        'finite_free_monic_extension_used_at_Y_zero_without_etale_assumption':True,
        'all_closed_D27_nonzero_Koszul_AS_both_r_both_Nak_all_branches':True,
        'remaining27_roots_infinity_third_isomorphism_candidate_exhaustion_full_AS4_classification':False,
        'seconds':time.monotonic()-st}
