from pathlib import Path
import json,gzip
exec(Path('work/5197_Sunit_quintic_identity_span.py').read_text().split('for d in[2,4,6]:')[0])
rec=json.load(open('work/5202_Sunit_DHC_QQ_identity.json'));coef=[R.zero for _ in range(30)]
for row in rec['span_certificate']['identities'][0]:
 typ,i,inds,a,b=rec['source_keys'][row['source']];q=R.domain.from_sympy(S.Rational(row['coefficient']))*x**a*y**b
 for k in inds:q*=vs[k]
 coef[i+(15 if typ=='Phi'else 0)]+=q
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Sunit_marked_root_necessity';lit={'status':'EXACT_QQ_SUNIT_P_DHC_IDENTITY_MOD_GAMMA','variables':data['variables'],'sources':data['sources'][:30],'P':data['P'],'coefficients':[str(q)for q in coef],'span_discovery_certificate':rec}
with gzip.GzipFile('work/5211_Sunit_DHC_exact_literals.json.gz','wb',mtime=0)as f:f.write((json.dumps(lit,indent=2)+'\n').encode())
s=Path('code/first_I_resonant_Szero_coefficient_restriction.py').read_text().split('def verify_Szero_coefficient_restriction')[0]
s=s.replace('A,B,C,D,f,j,p,w,x,y=ctx.gens()','A,H,C,D,f,j,p,w,x,y=ctx.gens();B=y+2*C-2*H').replace('V[9]=j;V[11]=w','V[9]=j;V[11]=w;V[4]=ctx.constant(1)').replace('V[4]==zero','V[4]==ctx.constant(1)')
Path('code/first_I_resonant_Sunit_marked_root_necessity.py').write_text(s+'''\ndef verify_DHC_necessity(root,literal):
    st=time.monotonic();names=('A','H','C','D','f','j','p','w','x','y');ctx=fmpq_mpoly_ctx.get(names)
    A,H,C,D,f,j,p,w,x,y=ctx.gens();zero=ctx.constant(0)
    assert tuple(literal['variables'])==names
    fresh,P=sources_from_original(root,ctx)
    def parse(q):return fmpq_mpoly(q.replace('**','^'),ctx)
    src=[parse(q)for q in literal['sources']];co=[parse(q)for q in literal['coefficients']]
    assert len(src)==len(co)==30 and src==fresh[:30] and parse(literal['P'])==P
    total=sum((a*b for a,b in zip(src,co)),zero)-P*(D+H*C)
    quotient,remainder=divmod(total,fresh[-1]);assert remainder==zero and quotient*fresh[-1]==total
    print('PASS_FRESH_ORIGINAL_SUNIT_QQ_P_DHC_IDENTITY',time.monotonic()-st,flush=True)
    return {'status':'PASS_ALL_CLOSED_ORIGINAL_SUNIT_PUNIT_D_EQUALS_MINUS_HC',
      'all30_sources_and_P_fresh_exact_equality':True,'coefficient_monomial_count':sum(len(q.to_dict())for q in co),
      'Gamma_multiple_monomial_count':len(quotient.to_dict()),'seconds':time.monotonic()-st}
''')
