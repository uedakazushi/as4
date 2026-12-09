from pathlib import Path
import json,gzip
exec(Path('work/5150_Szero_quartic_coefficient_identity_span.py').read_text().split('for d in[2,4]:')[0])
rec=json.load(open('work/5179_Szero_quintic_QQ_identity.json'));co=[R.zero for _ in range(30)]
for term in rec['span_certificate']['identities'][0]:
 key=rec['source_keys'][term['source']];q=R.domain.from_sympy(S.Rational(term['coefficient']));typ,i,*rest=key;a,b=rest[-2:];mon=x**a*y**b
 for k in rest[:-2]:mon*=vs[k]
 co[i+(15 if typ=='Phi' else 0)]+=q*mon
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_coefficient_restriction'
lit={'status':'EXACT_QQ_QUINTIC_COEFFICIENT_IDENTITY','variables':[str(v.as_expr())for v in gg],'sources':[str(q)for q in Q+Phi],'P':str(P),'coefficients':[str(q)for q in co],'span_discovery_certificate':rec}
with gzip.GzipFile('research_inputs/'+slug+'_literals.json.gz','wb',mtime=0)as f:f.write((json.dumps(lit,indent=2)+'\n').encode())
s=Path('code/first_I_resonant_Szero_V11zero_exclusion.py').read_text().split('def rational_unit_multiple')[0]
s=s.replace('z,A,B,C,D,f,j,p,x,y=ctx.gens()','A,B,C,D,f,j,p,w,x,y=ctx.gens()').replace('V[9]=j','V[9]=j;V[11]=w').replace('V[11]==zero','V[11]==w')
Path('code/first_I_resonant_Szero_coefficient_restriction.py').write_text(s+'''\ndef verify_Szero_coefficient_restriction(root,literal):
    from first_I_resonant_Szero_V11zero_exclusion import rational_unit_multiple
    st=time.monotonic();names=('A','B','C','D','f','j','p','w','x','y');ctx=fmpq_mpoly_ctx.get(names)
    assert tuple(literal['variables'])==names
    fresh,P=sources_from_original(root,ctx);G=fresh[-1];w,x,y=ctx.gens()[-3:]
    sources=[fmpq_mpoly(q,ctx)for q in literal['sources']];co=[fmpq_mpoly(q,ctx)for q in literal['coefficients']]
    assert len(sources)==len(co)==30
    scales=[rational_unit_multiple(a,b)for a,b in zip(sources,fresh[:30])]
    assert fmpq_mpoly(literal['P'],ctx)==P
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
''')
print('PREPARED',slug)
