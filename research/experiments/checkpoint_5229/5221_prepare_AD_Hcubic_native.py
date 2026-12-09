from pathlib import Path
import json,gzip
exec(Path('work/5216_AD_Hcubic_bounded_coefficient_span.py').read_text().split('for d in[2,4,6]:')[0])
rec=json.load(open('work/5218_AD_Hcubic_QQ_identity.json'));co=[R.zero for _ in range(30)]
for row in rec['span_certificate']['identities'][0]:
 idx,a,b,c,e=rec['source_keys'][row['source']];qi,es=data['source_keys'][idx];q=R.domain.from_sympy(S.Rational(row['coefficient']))*H**a*C**b*x**c*y**e*f**es[0]*j**es[1]*p**es[2];co[qi]+=q
literal={'status':'EXACT_QQ_AD_CONDITIONAL_P_HCUBIC_MOD_GAMMA','variables':['H','C','x','y','f','j','p'],'coefficients':[str(q)for q in co],'span_discovery_certificate':rec}
with gzip.GzipFile('work/5221_AD_Hcubic_exact_literals.json.gz','wb',mtime=0)as f:f.write((json.dumps(literal,indent=2)+'\n').encode())
pth=Path('code/first_I_resonant_Sunit_marked_root_necessity.py');s=pth.read_text();assert 'def verify_AD_conditional_cubic'not in s
pth.write_text(s+'''\ndef verify_AD_conditional_cubic(root,literal):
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
''')
