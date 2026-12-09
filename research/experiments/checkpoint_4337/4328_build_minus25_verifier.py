from pathlib import Path
P='scalar_quarter_two_point_balanced_nondeg_';old=P+'form_I_xy_one_recovered_values_exhaustion';slug=P+'form_I_xy_one_q_minus25_complete';s=Path('code/verify_'+old+'.py').read_text().replace("SLUG='"+old+"'","SLUG='"+slug+"'");s=s.replace(" q=fmpq(rec['q'])"," q=fmpq(-25);chart=rec['chart'];expected={'finite':6,'boundary_one':2,'boundary_zero':0}[chart]");a=s.index(' seen={(0,)*10}');b=s.index(" for chart in ['one','zero']:",a);s=s[:a]+''' if expected:
  seen={(0,)*10};queue=[(0,)*10]
  while queue:
   m=queue.pop()
   for j in range(10):
    mm=list(m);mm[j]+=1;mm=tuple(mm)
    if mm in seen or any(all(a>=b for a,b in zip(mm,l))for l in lt):continue
    seen.add(mm);queue.append(mm);assert len(seen)<=expected
  assert len(seen)==expected and not normal_zero(one)
 else:assert G==[one];seen=set()
 chart_generators=[u[8]-one]if chart=='finite'else[u[8],u[7]-one if chart=='boundary_one'else u[7]]
 assert all(normal_zero(f)for f in borders+Q+chart_generators+[z*P-one])
 for ignored in [0]:
'''+s[b+len(" for chart in ['one','zero']:\n"):];s=s.replace("source['source']+['u8-1'if chart=='one'else'u8','z*'+source['P']+'-1']","source['source']+(['u8-1']if chart=='finite'else['u8','u7-1'if chart=='boundary_one'else'u7'])+['z*'+source['P']+'-1']");s=s.replace("actual==(G if chart=='one'else[one])","actual==G");a=s.index(" reports.append(");s=s[:a]+''' reports.append({'q':str(q),'chart':chart,'quotient_length':expected,'QQ_basis_size':len(G),'independent_S_pairs':len(G)*(len(G)-1)//2,'independent_original_inputs':len(borders+Q+chart_generators+[z*P-one]),'standard_monomials':[list(m)for m in sorted(seen)]});print('PASS_ORIGINAL_QQ_MINUS25_CHART',chart,expected,time.monotonic()-start,flush=True)
parent=json.loads((ROOT/inp['infinity_certificate']).read_text());assert parent['status']=='PASS_BOTH_ORIGINAL_INFINITY_BRANCHES_PUNIT_KOSZUL_AS'and next(r for r in parent['branches']if r['branch']=='quadratic')['accepted_norms']==197
nc=fmpq_mpoly_ctx.get(('n',));old=json.loads((ROOT/inp['parent_n_factor_data']).read_text());gcds=[]
for branch,poly in [('rational','25*n^6-1'),('quadratic','n^3-5')]:
 g=fmpq_mpoly(poly,nc);factors=next(r['factors']for r in old['records']if r['branch']==branch);assert all(fmpq_mpoly(r['polynomial'],nc).gcd(g).is_constant()for r in factors);gcds.append({'branch':branch,'target':poly,'all_old_source_point_and_inverse_norm_factors_unit':True})
import sympy as S
ss=S.Symbol('s');rr=(-25+1)*(9*(-25)+1)*ss**2+(-25)*(6*(-25)-2)*ss+(-25)**2;assert S.discriminant(rr,ss)!=0 and rr.subs(ss,-S.Rational(1,10))!=0
out={'status':'PASS_Q_MINUS25_ORIGINAL_EIGHT_REDUCED_KOSZUL_AS_COMPLETE','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'charts':reports,'finite_old_certificate_unit_checks':gcds,'finite_AS_points':6,'infinity_AS_points':2,'original_candidate_scheme_length':8,'scheme_reduced':True,'all_original_candidates_are_Koszul_AS':True,'classes_per_Nak_sign':4,'graded_automorphism_group_each':'Gm','full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\\n');print(out['status'],out['seconds'],flush=True)
''';Path('code/verify_'+slug+'.py').write_text(s)
