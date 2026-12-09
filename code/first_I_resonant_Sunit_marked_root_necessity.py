"""Rebuild original all-closed t=0 equations and verify a literal QQ unit identity.

No computer algebra system is needed for replay. Polynomial source matching
allows only nonzero rational constant normalizations, checked coefficientwise.
"""
from pathlib import Path
import json,time,functools,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq

def sources_from_original(root,ctx):
    root=Path(root);A,H,C,D,f,j,p,w,x,y=ctx.gens();B=y+2*C-2*H;zero=ctx.constant(0)
    family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())
    qc=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
    pc=fmpq_mpoly_ctx.get(('x','y','t'))
    @functools.cache
    def parameter(text):
        return sum((co*x**int(a)*y**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),zero)
    V=[zero]*12;V[1]=A;V[3]=B;V[5]=f;V[6]=C;V[8]=D;V[9]=j;V[11]=w;V[4]=ctx.constant(1)
    V[7]=x*f+y*j-(x*y+1)*p/4;V[0]=(x*y+3)*p/2-2*x*f-2*y*j
    rows=[[parameter(text)for text in row]for row in family['linear_rows']]
    assert rows[1][2]==ctx.constant(fmpq(2,3))and rows[2][10]==ctx.constant(1)
    V[2]=-sum((co*V[k]for k,co in enumerate(rows[1])if k!=2),zero)*fmpq(3,2)
    V[10]=-sum((co*V[k]for k,co in enumerate(rows[2])if k!=10),zero)
    assert V[4]==ctx.constant(1) and V[11]==w and V[0]+2*V[7]==p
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



def verify_DHC_necessity(root,literal):
    st=time.monotonic();names=('A','H','C','D','f','j','p','w','x','y');ctx=fmpq_mpoly_ctx.get(names)
    A,H,C,D,f,j,p,w,x,y=ctx.gens();zero=ctx.constant(0)
    assert tuple(literal['variables'])==names
    fresh,P=sources_from_original(root,ctx)
    assert fresh[10]==-8*A*H-4*A*y-8*D*y+8*w+24
    def parse(q):return fmpq_mpoly(q.replace('**','^'),ctx)
    src=[parse(q)for q in literal['sources']];co=[parse(q)for q in literal['coefficients']]
    assert len(src)==len(co)==30 and src==fresh[:30] and parse(literal['P'])==P
    total=sum((a*b for a,b in zip(src,co)),zero)-P*(D+H*C)
    quotient,remainder=divmod(total,fresh[-1]);assert remainder==zero and quotient*fresh[-1]==total
    print('PASS_FRESH_ORIGINAL_SUNIT_QQ_P_DHC_IDENTITY',time.monotonic()-st,flush=True)
    return {'status':'PASS_ALL_CLOSED_ORIGINAL_SUNIT_PUNIT_D_EQUALS_MINUS_HC',
      'all30_sources_and_P_fresh_exact_equality':True,'coefficient_monomial_count':sum(len(q.to_dict())for q in co),
      'Gamma_multiple_monomial_count':len(quotient.to_dict()),'seconds':time.monotonic()-st}

def verify_AD_conditional_cubic(root,literal):
    st=time.monotonic();names=('H','C','x','y','f','j','p');ctx=fmpq_mpoly_ctx.get(names)
    H,C,x,y,f,j,p=ctx.gens();zero=ctx.constant(0)
    assert tuple(literal['variables'])==names
    original=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'))
    src,P=sources_from_original(root,original)
    images=[2*H*(y-2*H-C),H,C,-H*C,f,j,p,H*y*y-4*H**3-2*H*(H+y)*C-3,x,y]
    fresh=[q.compose(*images)for q in src];P=P.compose(*images)
    co=[fmpq_mpoly(q.replace('**','^'),ctx)for q in literal['coefficients']];assert len(co)==30
    total=sum((a*b for a,b in zip(fresh[:30],co)),zero)-P*(H**3-y*H*H+x*H-1)
    quotient,remainder=divmod(total,fresh[-1]);assert remainder==zero and quotient*fresh[-1]==total
    print('PASS_FRESH_QQ_CONDITIONAL_AD_P_HCUBIC_IDENTITY',time.monotonic()-st,flush=True)
    return {'status':'PASS_AD_CONDITIONAL_PUNIT_H_IS_MARKED_CUBIC_ROOT',
      'fresh_original_Q15_Phi15_P_and_Q10_w_substitution':True,
      'assumes_D_equals_minus_HC_and_A_equals_2H_y_minus2H_minusC':True,
      'coefficient_monomial_count':sum(len(q.to_dict())for q in co),
      'Gamma_multiple_monomial_count':len(quotient.to_dict()),'seconds':time.monotonic()-st}

def verify_conditional_odd_recovery(root):
    st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('H','I','C','y','LF','MP','f'));H,I,C,y,LF,MP,f=ctx.gens();zero=ctx.constant(0)
    unit=H*I-1
    def red(q):return divmod(q,unit)[1]
    original=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original(root,original)
    x=I+y*H-H*H
    images=[2*H*(y-2*H-C),H,C,-H*C,f,(f+LF)*I*I,(2*f+MP)*I,
      H*y*y-4*H**3-2*H*(H+y)*C-3,x,y]
    rows=[[-2*(C+2*H),-C*H**3+C*H*H*y+C-H**4+H**3*y+2*H],
      [-4*(C+2*H),-2*C*H**3+2*C*H*H*y+2*C-4*H**4+5*H**3*y-H*H*y*y+3*H+y],
      [2*(-C*H*H-2*H**3+H*H*y+1),C*H*H+3*H**3-2*H*H*y-1]]
    for idx,power,row in zip([0,2,4],[2,1,2],rows):
        assert red(H**power*src[idx].compose(*images)-row[0]*LF-row[1]*MP)==zero
    B0=-2*H**3+H*H*y-1
    m01=rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    m02=rows[0][0]*rows[2][1]-rows[0][1]*rows[2][0]
    assert m01==2*(C+2*H)*(y-H)*B0
    assert m02==-2*H**3*(y-H)*(-C*C*H-3*C*H*H+C*H*y-2*H**3+H*H*y-1)
    assert red(B0+H*(3*H*H-2*y*H+x))==zero
    v=ctx.gens();special=[H,I,-2*H,y,LF,MP,f]
    assert m02.compose(*special)==2*H**3*(y-H)*(H*H*y+1)
    assert red((x*y-1).compose(H,I,C,-I*I,LF,MP,f))==zero
    print('PASS_FRESH_THREE_ODD_EQUATIONS_AND_TWO_MINORS_GIVE_CONDITIONAL_J_P_RECOVERY',time.monotonic()-st,flush=True)
    return {'status':'PASS_AD_CUBIC_CONDITIONAL_XY_NOT1_OR17_J_EQUALS_F_OVER_H2_AND_P_EQUALS_2F_OVER_H',
      'fresh_original_Q_indices':[0,2,4],'two_literal_minor_identities_QQ':True,
      'rank_two_uses_written_case_argument_and_parent_discriminant_exclusion':True,
      'conditions':['D=-HC','A=2H(y-2H-C)','H^3-yH^2+xH-1=0','Gamma=0','xy!=1,17'],
      'seconds':time.monotonic()-st}

def verify_conditional_Laurent_quadric(root):
    st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('H','I','C','y','f'));H,I,C,y,f=ctx.gens();zero=ctx.constant(0)
    original=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));src,P=sources_from_original(root,original)
    x=I+y*H-H*H
    images=[2*H*(y-2*H-C),H,C,-H*C,f,f*I*I,2*f*I,H*y*y-4*H**3-2*H*(H+y)*C-3,x,y]
    Q=4*C*C*H**4+12*C*H**5-4*C*H**4*y+10*H**6-7*H**5*y+H**4*y*y+5*H**3-H*H*y
    Q+=(2*H**4-3*H**3*y+H*H*y*y+H-y)*f*f
    assert divmod(H**3*src[1].compose(*images)+2*Q,H*I-1)[1]==zero
    print('PASS_FRESH_ORIGINAL_Q1_GIVES_CONDITIONAL_LAURENT_QUADRIC',time.monotonic()-st,flush=True)
    return {'status':'PASS_AD_CUBIC_ODD_RECOVERY_CONDITIONAL_LAURENT_QUADRIC_NECESSITY',
      'only_parameter_denominators_are_powers_of_nonzero_H':True,'seconds':time.monotonic()-st}
