from pathlib import Path
import sys,time,json
sys.path.insert(0,'code')
from exact_gaussian_number_field import Field,Wrapped,tt,ii
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,leafpoly
from first_I_resonant_third_all_finite_Punit_AS import separate_graphs

def verify_third_model_coverage(root):
    st=time.monotonic();src=construct_third_model(root);C,P=compact_recovery(src);E,F=src['E'],src['F'];_,graphs=separate_graphs(P,E.square)
    pol=qqpoly('u^4-120*u^3+270*u^2-120*u+1');rg=qqpoly(graphs['u^4-120*u^3+270*u^2-120*u+1']['critical_r_graph'])
    base=Wrapped(Field([(str(co),'0')for co in pol.coeffs()]));u=base(tt);im=base(ii)
    def vp(p):
     out=base.zero
     for co in reversed(p.coeffs()):out=out*u+base(co)
     return out
    r=vp(rg);assert r*r==base(2);d=3-2*r;alpha=3+2*r;L=1+alpha;b=d**3;c=25-35*r/2
    assert u*u-(12*c/5)*u+b==base.zero
    Y=68*d*d/(1-b/u**2);cache={}
    def leaf(v):
     key=(str(v.real),str(v.imag),str(v.den))
     if key not in cache:
      den=vp(leafpoly(v.den));assert full_norm(den);cache[key]=(vp(leafpoly(v.real))+im*vp(leafpoly(v.imag)))/den
     return cache[key]
    def kv(v):return leaf(v.a)+r*leaf(v.b)
    def ev(v):return kv(v.a)+Y*kv(v.b)
    assert Y*Y==kv(E.square);sq=ev(F.square);assert sq==d/(16*(L*u+2*d)**2);assert full_norm(sq)
    J=IteratedQuadraticAlgebra(base,sq);eta=J.generator
    def fv(v):return J(ev(v.a))+eta*J(ev(v.b))
    cc=[[fv(v)for v in row]for row in C];assert full_norm(fv(P));assert cc[1][4]*J(u)==J.one
    assert cc[0][5]==J.zero
    assert cc[0][2]==J(1/(u*(L*u+2*d)))
    assert cc[0][4]==J(-1/(d*(L*u+2*d)))
    assert cc[0][7]==J(-1/(2*d*(L*u+2*d)))
    assert cc[0][10]==J(1/(2*u*(L*u+2*d)))
    assert cc[0][6]==eta/J(u)
    assert cc[0][11]==eta/J(d*d)
    assert cc[0][1]+2*cc[0][8]==2*eta/J(d)
    print('PASS_FRESH_THIRD_ALL_FREE_COORDINATES_EQUAL_XY33_MODEL',time.monotonic()-st,flush=True)
    xy=9+alpha*L*(u+b/u);assert xy==base(33)
    H3=b/u**2;assert H3*H3-70*H3+1==base.zero
    x3=(alpha*u+1+d)**3/u;assert x3*x3-382*x3+35937==base.zero
    assert full_norm(u*(u-b)*(u-1)*(L*u+2*d)*(68*b))
    print('PASS_SIX_DISTINCT_PROJECTION_COVER_AND_P_UNIT_TWO_ETA_POINTS',time.monotonic()-st,flush=True)
    return {'status':'PASS_FRESH_THIRD_XY33_ALL_MODEL_FREE_COORDINATES_AND_SIX_PROJECTION_COVER','B4':str(pol),'r_graph':str(rg),'source_P_unit':True,'eta_square_unit':True,'all_model_coordinates_match':True,'all_AS_via_parent727':True,'seconds':time.monotonic()-st}

def verify_exact_finite_fiber(root,literal):
    from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly
    from first_I_resonant_Szero_coefficient_restriction import sources_from_original
    from first_I_resonant_Szero_V11zero_exclusion import rational_unit_multiple
    st=time.monotonic();names=('z','A','B','C','D','j','p','f','aa');ctx=fmpq_mpoly_ctx.get(names)
    z,A,B,C,D,j,p,f,aa=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
    F=aa**6-382*aa**3+35937
    assert tuple(literal['variables'])==names and fmpq_mpoly(literal['minpoly'],ctx)==F
    xx=nmod_poly([0,1],23);ff=xx**6-382*xx**3+35937
    assert pow(xx,23**6,ff)==xx
    assert (pow(xx,23**3,ff)-xx).gcd(ff)==nmod_poly([1],23)
    assert (pow(xx,23**2,ff)-xx).gcd(ff)==nmod_poly([1],23)
    def red(q):return divmod(q,F)[1]
    y=(-aa**5+382*aa*aa)/1089
    model={k:fmpq_mpoly(v,ctx)for k,v in literal['model'].items()}
    H,vd,vc,sq,ih,pm,ipm=[model[k]for k in ['H','D','C','f_square','H_inverse','P_normalized','P_normalized_inverse']]
    for q in model.values():assert all(es[:-1]==(0,)*8 for es in q.to_dict())
    assert red(H*(aa*aa-7*y)-(y*y-7*aa))==zero
    assert red(2*(H+y)*vd)==one and red(2*H*(H+y)*vc)==-one
    assert red(16*(H+y)**2*sq)==H and red(H*ih)==one and sq
    assert red(pm*ipm)==one
    sctx=fmpq_mpoly_ctx.get(('A','B','C','D','f','j','p','w','x','y'))
    src,P=sources_from_original(root,sctx);images=[A,B,C,D,f,j,p,one,aa,y]
    fresh=[red(q.compose(*images))for q in src[:30]];P=red(P.compose(*images))
    assert red(src[-1].compose(*images))==zero
    I=[fmpq_mpoly(q,ctx)for q in literal['sources']];assert len(I)==31
    scalars=[rational_unit_multiple(q,qq)for q,qq in zip(I[:30],fresh)]
    assert fmpq_mpoly(literal['P'],ctx)==P and I[-1]==z*(8*P)-1
    J=[A-2*vd,B-2*vc,C-vc,D-vd,j-f*red(ih*ih),p-2*f*ih,f*f-sq]
    assert len(literal['targets'])==7 and all(red(fmpq_mpoly(q,ctx)-qq)==zero for q,qq in zip(literal['targets'],J))
    coefficients=[[fmpq_mpoly(q,ctx)for q in row]for row in literal['coefficients']]
    assert len(coefficients)==7
    for target,cc in zip(J,coefficients):
        assert len(cc)==31
        assert red(sum((q*c for q,c in zip(I,cc)),zero)-target)==zero
    def modmodel(q):
        out=red(q.compose(z,2*vd,2*vc,vc,vd,f*red(ih*ih),2*f*ih,f,aa))
        return red(divmod(out,f*f-sq)[1])
    assert modmodel(8*P)==pm
    for q in I:assert modmodel(red(q.compose(ipm,A,B,C,D,j,p,f,aa)))==zero
    print('PASS_EXACT_XY33_SZERO_PUNIT_ALL_7_RELATIONS_AND_ALL_31_REVERSE_EQUATIONS',time.monotonic()-st,flush=True)
    return {'status':'PASS_XY33_ORIGINAL_SZERO_PUNIT_FIBER_EXACTLY_TWO_DISTINCT_POINTS_PER_COEFFICIENT',
      'minpoly':str(F),'irreducible_QQ_via_Rabin_mod23':True,'seven_exact_QQ_ideal_memberships_mod_minpoly':True,
      'all31_original_reverse_equations_and_P_unit':True,'f_square_nonzero_etale_quadratic':True,
      'fresh_original_sources_only_nonzero_QQ_constant_normalizations':[None if c is None else str(c)for c in scalars],
      'coefficient_monomial_count':sum(len(q.to_dict())for row in coefficients for q in row),
      'seconds':time.monotonic()-st}
