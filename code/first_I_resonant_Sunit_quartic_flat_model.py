"""Fresh Laurent Pfaffian necessity, f-zero QQ identity, primitive quartic model."""
from pathlib import Path
import time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original

def verify_quartic_flat_model(root,literal):
    st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('C','H','I','y','f'));C,H,I,y,f=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
    relation=H*I-1
    def red(q):return divmod(q,relation)[1]
    original=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));original_src,original_P=sources_from_original(root,original)
    x=I+y*H-H*H
    images=[2*H*(y-2*H-C),H,C,-H*C,f,f*I*I,2*f*I,H*y*y-4*H**3-2*H*(H+y)*C-3,x,y]
    src=[q.compose(*images)for q in original_src];P=original_P.compose(*images)
    Q=4*C*C*H**4+(12*H**5-4*H**4*y)*C+10*H**6-7*H**5*y+H**4*y*y+5*H**3-H*H*y
    Q+=(2*H**4-3*H**3*y+H*H*y*y+H-y)*f*f
    assert red(H**3*src[1]+2*Q)==zero
    Qmonic=red(Q*I**4/4);assert Qmonic.to_dict().get((2,0,0,0,0))==fmpq(1)
    def normal(q):return red(divmod(q,Qmonic)[1])
    R=8*C*H**4*(H**3-1)+16*H**8-10*H**7*y+H**6*y*y+6*H**5-H*H
    R+=(8*H**6-10*H**5*y+3*H**4*y*y+6*H**3-4*H*H*y+1)*f*f
    assert normal(H**6*src[17]+2*f*(H*H*y+1)*R)==zero
    def atzero(q):return q.compose(C,H,I,y,zero)
    Qmonic0=atzero(Qmonic)
    def normal0(q):return red(divmod(q,Qmonic0)[1])
    cc=fmpq_mpoly_ctx.get(('H','I','y'));hh,ii,yy=cc.gens()
    assert tuple(literal['variables'])==('H','I','y')
    S=[[fmpq_mpoly(v.replace('**','^'),cc)for v in row]for row in literal['sources']]
    target=[fmpq_mpoly(v.replace('**','^'),cc)for v in literal['target']]
    cof=[fmpq_mpoly(v,cc)for v in literal['coefficients']]
    assert len(S)==len(cof)==19 and len(target)==2
    for k in range(2):assert sum((a*row[k]for a,row in zip(cof,S)),cc.constant(0))==target[k]
    def liftvec(row):return row[0].compose(H,I,y)+C*row[1].compose(H,I,y)
    K=H*(H-y)**2-8;T=8*H**6-8*H**5*y+H**4*y*y+40*H**3-6*H*H*y+1;GammaH=-K*T
    assert red(H**3*src[-1]-GammaH)==zero
    assert red(H*(x-y*H)+H**3-1)==zero
    assert 16*H**3-H**4-70*H*H+343==-(H-7)**2*(H*H-2*H-7)
    fresh=[atzero(q)for q in src[15:30]]+[GammaH,C*GammaH,relation,C*relation]
    for a,b in zip(S,fresh):assert normal0(liftvec(a)-b)==zero
    assert normal0(liftvec(target)-atzero(P*R))==zero
    print('PASS_FRESH_ALL15_PHI_FZERO_SOURCE_BINDING_AND_19_QQ_PRODUCTS_P0R0',time.monotonic()-st,flush=True)
    D=8*H**4*(H**3-1)
    N=-(R-C*D)
    q2=4*H**4;q1=12*H**5-4*H**4*y;q0=Q-q2*C*C-q1*C
    B0=-2*H**3+H*H*y-1;a=-4*H**3+3*H*H*y-1
    b=12*H**6-16*H**5*y+3*H**4*y*y+24*H**3-10*H*H*y-1
    J=a*a*f**4+2*H*H*b*f*f+H**4*T
    assert q2*N*N+q1*N*D+q0*D*D==4*H**4*B0*B0*J
    ys=(4*H**3+1)*I*I/3
    assert red(a.compose(C,H,I,ys,f))==zero
    assert red(b.compose(C,H,I,ys,f)+4*(H**3-1)**2)==zero
    print('PASS_EXACT_QUARTIC_ELIMINANT_AND_ALL_CLOSED_PRIMITIVE_COEFFICIENT_TEST',time.monotonic()-st,flush=True)
    return {'status':'PASS_ORIGINAL_SUNIT_PUNIT_LAURENT_R_NECESSITY_AND_PRIMITIVE_QUARTIC_FLAT_MODEL',
      'fresh_Q1_and_Phi17_factor_identity':True,'fzero_19_source_QQ_vector_identity_source_bound_to_original_all15Phi':True,
      'fzero_coefficient_monomial_count':sum(len(q.to_dict())for q in cof),
      'Punit_implies_R_zero_also_at_fzero':True,
      'Gamma_H_exact_factorization':True,'eliminant_D2Q_equals_4H4B0square_J':True,
      'a_zero_implies_b_minus4_H3_minus1_square':True,
      'quartic_J_primitive_at_all_Hunit_H3not1_geometric_base_points':True,
      'geometric_exhaustion_requires_written_flatness_generic_identification_and_proper_closure':True,
      'seconds':time.monotonic()-st}

def verify_generic_quartic_identification(root,report=None):
    import sympy as S,itertools
    from first_I_resonant_full_candidates import verify_full_models
    from first_I_resonant_third_degree2_Koszul import decode
    from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
    from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
    st=time.monotonic();report=verify_full_models(root) if report is None else report
    hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(B,2);h=K(B(hs));r=K.generator
    alpha=3+2*r;delta=3-2*r;y=(1+alpha)*h+delta/h**2;xx=alpha*h*h+(1+delta)/h
    records=[]
    for ix,(root,rec)in enumerate(zip([h,alpha*h,delta/h**2],report['models'])):
        Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K))
        F=IteratedQuadraticAlgebra(Et,decode(rec['f_square_in_full_rank2_s_algebra'],Et))
        V=[decode(q,F)for q in rec['V']];s=V[4];assert full_norm(s)
        v=[q/s for q in V];H,Y=F(root),F(y);C,f=v[6],v[5]
        assert v[1]==2*H*(Y-2*H-C) and v[8]==-H*C and v[3]==Y+2*C-2*H
        assert v[9]==f/H**2 and v[0]+2*v[7]==2*f/H
        assert v[11]==H*Y*Y-4*H**3-2*H*(H+Y)*C-3
        D=8*H**4*(H**3-1)
        R=C*D+16*H**8-10*H**7*Y+H**6*Y*Y+6*H**5-H*H
        R+=(8*H**6-10*H**5*Y+3*H**4*Y*Y+6*H**3-4*H*H*Y+1)*f*f
        a=-4*H**3+3*H*H*Y-1;b=12*H**6-16*H**5*Y+3*H**4*Y*Y+24*H**3-10*H*H*Y-1
        T=8*H**6-8*H**5*Y+H**4*Y*Y+40*H**3-6*H*H*Y+1
        assert not R and not(a*a*f**4+2*H*H*b*f*f+H**4*T)
        assert full_norm(D)and full_norm(a)
        powers=[F.one,f,f*f,f*f*f]
        columns=[[q.a.a,q.a.b,q.b.a,q.b.b]for q in powers]
        determinant=K.zero
        for perm in itertools.permutations(range(4)):
            inv=sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4));term=K.one
            for j in range(4):term*=columns[j][perm[j]]
            determinant+=(-1 if inv%2 else 1)*term
        assert full_norm(determinant)
        records.append({'marked_root':ix,'all_normalized_parent_coordinates_match_Laurent_model':True,
          'R_and_J_zero_in_full_rank4_including_dual_nilpotents':True,
          'power_basis_1_f_f2_f3_exact_K_determinant_norm_nonzero':True})
        print('PASS_FRESH_GENERIC_QUARTIC_RANK4_IDENTIFICATION',ix,time.monotonic()-st,flush=True)
    return {'status':'PASS_ALL_THREE_GENERIC_PRIMITIVE_QUARTICS_EQUAL_ORIGINAL_RANK4_MODELS',
      'records':records,'seconds':time.monotonic()-st}

def verify_exceptional_projection_coverage(root,report=None):
    import sympy as S
    from exact_gaussian_number_field import Field,Wrapped,tt,ii
    from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
    from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
    from first_I_resonant_full_candidates import verify_full_models
    from first_I_resonant_third_degree2_Koszul import decode
    from first_I_resonant_third_degree40_open import qqpoly,leafpoly
    st=time.monotonic();report=verify_full_models(root)if report is None else report
    hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(B,2)
    modelctx=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));_,Ppoly=sources_from_original(root,modelctx)
    cases=[('n7',qqpoly('u^2-2'),'u','1',[4,4,4],12),
      ('n2minus2nminus7',qqpoly('u^2-2'),'u','u-1',[4,4,4],12),
      ('Gamma_xy1',qqpoly('u^6+6*u^3+1'),'(u^3+3)/2','u',None,8)]
    answers=[]
    for name,pol,rg,hg,expected,total in cases:
        assert pol.gcd(pol.derivative()).degree()==0
        base=Wrapped(Field([(str(co),'0')for co in pol.coeffs()]));nt=base(tt);im=base(ii)
        def vp(p,at=None):
            at=nt if at is None else at
            out=base.zero
            for co in reversed(p.coeffs()):out=out*at+base(co)
            return out
        rr=vp(qqpoly(rg));hh=vp(qqpoly(hg));assert rr*rr==base(2)and full_norm(hh)
        alpha=3+2*rr;delta=3-2*rr;xx=alpha*hh*hh+(1+delta)/hh;yy=(1+alpha)*hh+delta/hh**2
        if name=='n7':assert xx==base(7)and yy==base(7)
        elif name=='n2minus2nminus7':assert xx==yy and xx==1+2*rr and xx*xx-2*xx-7==base.zero
        else:assert xx*yy==base.one and xx**3==-17+12*rr and (xx**3)**2+34*xx**3+1==base.zero
        roots=[hh,alpha*hh,delta/hh**2];assert all(full_norm(roots[i]-roots[j])for i in range(3)for j in range(i+1,3))
        cache={}
        def leaf(v):
            key=(str(v.real),str(v.imag),str(v.den))
            if key not in cache:
                # The original univariate field calls its variable h; leafpoly
                # reads exponent tuples and is independent of the printed name.
                d=vp(leafpoly(v.den),hh);assert full_norm(d),('BOUNDARY_MODEL_DENOMINATOR',name,key)
                cache[key]=(vp(leafpoly(v.real),hh)+im*vp(leafpoly(v.imag),hh))/d
            return cache[key]
        def kv(v):return leaf(v.a)+rr*leaf(v.b)
        ranks=[]
        for index,(H0,rec)in enumerate(zip(roots,report['models'])):
            Eo=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K))
            Fo=IteratedQuadraticAlgebra(Eo,decode(rec['f_square_in_full_rank2_s_algebra'],Eo))
            E=IteratedQuadraticAlgebra(base,kv(Eo.square))
            def evE(v):return E(kv(v.a))+E.generator*E(kv(v.b))
            F=IteratedQuadraticAlgebra(E,evE(Fo.square))
            def evF(v):return F(evE(v.a))+F.generator*F(evE(v.b))
            V=[evF(decode(q,Fo))for q in rec['V']]
            assert V[11]==F.one and V[5]==F.generator and not V[4].b
            assert full_norm(V[4])and full_norm(V[4].a.b)
            # s has unit coefficient of the first quadratic generator and f is
            # the second generator, so all four coordinate-algebra directions embed.
            vv=[q/V[4]for q in V];H=F(H0)
            assert (F(yy)+2*vv[6]-vv[3])/2==H
            values=[vv[1],H,vv[6],vv[8],vv[5],vv[9],vv[0]+2*vv[7],vv[11],F(xx),F(yy)]
            pp=F.zero
            for es,co in Ppoly.to_dict().items():
                term=F(int(co.numerator))/int(co.denominator)
                for j,e in enumerate(es):
                    if e:term*=values[j]**int(e)
                pp+=term
            p4=pp**4;basis=[F.one,F(E.generator),F.generator,F(E.generator)*F.generator]
            columns=[]
            for v in basis:
                q=p4*v;columns.append([q.a.a,q.a.b,q.b.a,q.b.b])
            matrix=[[columns[j][i]for j in range(4)]for i in range(4)];rank=0
            for col in range(4):
                pivot=next((i for i in range(rank,4)if full_norm(matrix[i][col])),None)
                if pivot is None:
                    assert all(not matrix[i][col]for i in range(rank,4)),('NONUNIT_RANK_REMAINDER',name,index,col)
                    continue
                matrix[rank],matrix[pivot]=matrix[pivot],matrix[rank];inv=base.one/matrix[rank][col]
                matrix[rank]=[v*inv for v in matrix[rank]]
                for i in range(4):
                    if i!=rank:
                        q=matrix[i][col];matrix[i]=[a-q*b for a,b in zip(matrix[i],matrix[rank])]
                rank+=1
            assert all(not q for row in matrix[rank:]for q in row);ranks.append(rank)
        assert sum(ranks)==total,(name,ranks)
        if expected is not None:assert ranks==expected
        answers.append({'case':name,'constant_etale_base_modulus':str(pol),'r_graph':rg,'h_graph':hg,
          'all_full_rank4_source_models_regular':True,'s_f_generate_full_rank4_source_algebras':True,
          'three_marked_roots_pairwise_distinct':True,'Punit_lengths_via_rank_P_fourth_power':ranks,
          'total_Punit_length_matches_parent_complete_original_fiber':total})
        print('PASS_EXACT_EXCEPTIONAL_ORIGINAL_PROJECTION_LENGTH_COVER',name,ranks,time.monotonic()-st,flush=True)
    return {'status':'PASS_DIAGONAL_AND_XY1_RESONANT_ORIGINAL_PUNIT_BOUNDARY_FIBERS_COVERED_BY_GENERIC_MODEL_CLOSURES',
      'cases':answers,'uses_written_parent_lengths_12_12_8_and_closed_embedding_argument':True,'seconds':time.monotonic()-st}
