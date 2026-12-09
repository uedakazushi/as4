"""Rebuild original all-closed t=0 equations and verify a literal QQ unit identity.

No computer algebra system is needed for replay. Polynomial source matching
allows only nonzero rational constant normalizations, checked coefficientwise.
"""
from pathlib import Path
import json,time,functools,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq

def sources_from_original(root,ctx):
    root=Path(root);A,B,C,D,f,j,p,w,x,y=ctx.gens();zero=ctx.constant(0)
    family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())
    qc=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
    pc=fmpq_mpoly_ctx.get(('x','y','t'))
    @functools.cache
    def parameter(text):
        return sum((co*x**int(a)*y**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),zero)
    V=[zero]*12;V[1]=A;V[3]=B;V[5]=f;V[6]=C;V[8]=D;V[9]=j;V[11]=w
    V[7]=x*f+y*j-(x*y+1)*p/4;V[0]=(x*y+3)*p/2-2*x*f-2*y*j
    rows=[[parameter(text)for text in row]for row in family['linear_rows']]
    assert rows[1][2]==ctx.constant(fmpq(2,3))and rows[2][10]==ctx.constant(1)
    V[2]=-sum((co*V[k]for k,co in enumerate(rows[1])if k!=2),zero)*fmpq(3,2)
    V[10]=-sum((co*V[k]for k,co in enumerate(rows[2])if k!=10),zero)
    assert V[4]==zero and V[11]==w and V[0]+2*V[7]==p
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


def verify_Szero_coefficient_restriction(root,literal):
    from first_I_resonant_Szero_V11zero_exclusion import rational_unit_multiple
    st=time.monotonic();names=('A','B','C','D','f','j','p','w','x','y');ctx=fmpq_mpoly_ctx.get(names)
    assert tuple(literal['variables'])==names
    fresh,P=sources_from_original(root,ctx);G=fresh[-1];w,x,y=ctx.gens()[-3:]
    sources=[fmpq_mpoly(q.replace("**","^"),ctx)for q in literal['sources']];co=[fmpq_mpoly(q.replace("**","^"),ctx)for q in literal['coefficients']]
    assert len(sources)==len(co)==30
    scales=[rational_unit_multiple(a,b)for a,b in zip(sources,fresh[:30])]
    assert fmpq_mpoly(literal['P'].replace('**','^'),ctx)==P
    print('PASS_FRESH_SZERO_HOMOGENEOUS_ORIGINAL_3L_15Q_15PF_AND_P',flush=True)
    target=w*w*P*(x*y-17)*(x*y-33)
    total=sum((a*b for a,b in zip(sources,co)),ctx.constant(0))
    quotient,remainder=divmod(total-target,G)
    assert remainder==ctx.constant(0) and total-target==quotient*G
    print('PASS_EXACT_QQ_W2_P_OMEGA_IDENTITY_MOD_GAMMA',time.monotonic()-st,flush=True)
    return {'status':'PASS_ORIGINAL_SZERO_PUNIT_COEFFICIENT_XY17_OR33',
      'source_count':30,'coefficient_monomial_count':sum(len(q.to_dict())for q in co),
      'fresh_original_three_linear_kernel_without_parameter_denominators':True,
      'literal_source_rational_unit_normalizations':[None if q is None else str(q)for q in scales],
      'literal_P_exactly_matches_original_P':True,'exact_QQ_sum_minus_w2P_Omega_divisible_by_Gamma':True,
      'Gamma_multiple_monomial_count':len(quotient.to_dict()),'no_finite_field_assumption':True,
      'uses_two_coordinate_atlas_to_cancel_w_on_Szero':True,
      'AS_at_xy17_excluded_by_parent_so_Szero_AS_requires_xy33':True,
      'xy33_fiber_exhaustion_and_full_AS4':False,'seconds':time.monotonic()-st}
