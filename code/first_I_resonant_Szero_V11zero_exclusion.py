"""Rebuild original all-closed t=0 equations and verify a literal QQ unit identity.

No computer algebra system is needed for replay. Polynomial source matching
allows only nonzero rational constant normalizations, checked coefficientwise.
"""
from pathlib import Path
import json,time,functools,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq

def sources_from_original(root,ctx):
    root=Path(root);z,A,B,C,D,f,j,p,x,y=ctx.gens();zero=ctx.constant(0)
    family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())
    qc=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
    pc=fmpq_mpoly_ctx.get(('x','y','t'))
    @functools.cache
    def parameter(text):
        return sum((co*x**int(a)*y**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),zero)
    V=[zero]*12;V[1]=A;V[3]=B;V[5]=f;V[6]=C;V[8]=D;V[9]=j
    V[7]=x*f+y*j-(x*y+1)*p/4;V[0]=(x*y+3)*p/2-2*x*f-2*y*j
    rows=[[parameter(text)for text in row]for row in family['linear_rows']]
    assert rows[1][2]==ctx.constant(fmpq(2,3))and rows[2][10]==ctx.constant(1)
    V[2]=-sum((co*V[k]for k,co in enumerate(rows[1])if k!=2),zero)*fmpq(3,2)
    V[10]=-sum((co*V[k]for k,co in enumerate(rows[2])if k!=10),zero)
    assert V[4]==zero and V[11]==zero and V[0]+2*V[7]==p
    assert all(sum((co*v for co,v in zip(row,V)),zero)==zero for row in rows)
    # This parametrization of the three-linear kernel uses no parameter denominator.
    vc=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['x','y','t']))
    @functools.cache
    def power(k,e):return (V+[x,y,zero])[k]**e
    def evaluate(text):
        result=zero
        for es,co in fmpq_mpoly(text,vc).to_dict().items():
            term=ctx.constant(co)
            for k,e in enumerate(es):
                if e:term*=power(k,int(e))
            result+=term
        return result
    Q=[evaluate(text)for text in qc['known_six_quadrics']+[row['quadric']for row in qc['records']]+[qc['reflected_quadric']]]
    assert len(Q)==15
    CC=[[zero]*12 for _ in range(12)]
    for row,(a,b)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
        CC[a][b]=sum((parameter(text)*v for text,v in zip(row,V)if text!='0'),zero);CC[b][a]=-CC[a][b]
    @functools.cache
    def pf(ix):
        if not ix:return ctx.constant(1)
        return sum(((-1)**(k+1)*CC[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),zero)
    P=pf(tuple(range(6)))
    Phi=[pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2)]
    Gamma=8*x**3-x*x*y*y-70*x*y+8*y**3+343
    assert P and len(Phi)==15
    return Q+Phi+[Gamma],P

def rational_unit_multiple(literal,fresh):
    if not fresh:assert not literal;return None
    a,b=literal.to_dict(),fresh.to_dict();assert set(a)==set(b)
    mon=next(iter(b));ratio=a[mon]/b[mon];assert ratio and literal==fresh*ratio
    return ratio

def verify_two_coordinate_atlas(root,literal):
    st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('z','A','B','C','D','f','j','p','x','y'))
    fresh,P=sources_from_original(root,ctx);assert len(fresh)==31
    assert tuple(literal['variables'])==('z','A','B','C','D','f','j','p','x','y')
    assert literal['status']=='PASS_EXACT_QQ_SZERO_V11ZERO_UNIT_IDENTITY_MOD_GAMMA'
    I=[fmpq_mpoly(q,ctx)for q in literal['sources']];coefficients=[fmpq_mpoly(q,ctx)for q in literal['coefficients']]
    assert len(I)==len(coefficients)==32
    scalars=[rational_unit_multiple(a,b)for a,b in zip(I[:31],fresh)]
    sat=I[31];qq=sat+1;pp={}
    for es,co in qq.to_dict().items():
        assert es[0]==1;pp[(0,)+es[1:]]=co
    Pnormalized=ctx.from_dict(pp);scaleP=rational_unit_multiple(Pnormalized,P)
    assert scaleP and sat==ctx.gen(0)*(P*scaleP)-1
    print('PASS_FRESH_ALL_ORIGINAL_THREE_L_15Q_15_BORDER_PF_GAMMA_AND_P_UNIT_NORMALIZATIONS',time.monotonic()-st,flush=True)
    total=ctx.constant(0)
    for a,b in zip(I,coefficients):total+=a*b
    assert total==ctx.constant(1)
    count=sum(len(p.to_dict())for p in coefficients)
    print('PASS_EXACT_QQ_32_SOURCE_UNIT_IDENTITY_ALL_COEFFICIENTS',count,time.monotonic()-st,flush=True)
    return {'status':'PASS_RESONANT_ORIGINAL_PUNIT_NO_SIMULTANEOUS_V4_V11_ZERO',
        'fresh_original_three_linear_polynomial_parametrization_without_parameter_denominators':True,
        'fresh_original_necessary_Q15_count':15,'fresh_original_8Pf_border_count':15,
        'literal_source_matches_only_rational_constant_units':[None if c is None else str(c)for c in scalars],
        'principal_P_rational_normalization_unit':str(scaleP),'source_count':32,
        'coefficient_monomial_count':count,'exact_sum_sources_times_coefficients_equals_one':True,
        'all_closed_resonant_original_Punit_candidates_have_v4_nonzero_or_v11_nonzero':True,
        'uses_parent_all_closed_tzero_threeL_and_Q15_necessity':True,
        'full_Szero_V11_nonzero_coefficient_exhaustion_and_fullAS4':False,'seconds':time.monotonic()-st}
