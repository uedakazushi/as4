exec(open('work/687_curv211_candidate_relations.py').read().split('aa,tt,bb,ee=')[0])
cases={'line_plus':{4:1,5:-s.I/2,8:3+s.I,10:(-1+3*s.I)/2,11:2*s.I,14:1},'conic_endpoint':{4:1,5:s.Rational(-1,2),8:2,10:1,11:2}}
for name,values in cases.items():
 v=[s.Integer(0)]*18
 for j,co in values.items():v[j]=s.sympify(co)
 C=s.zeros(12)
 for(a,b),co in zip(combinations(range(12),2),N*s.Matrix(v)):C[a,b]=co;C[b,a]=-co
 if C[:6,:6].det()==0 or (C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]).applyfunc(s.simplify)!=s.zeros(6):print('INVALID_RANK',name,flush=True);continue
 Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q,locals=dict(zip('abcd',Y))))for q in rec['quadrics']],*[s.I*w for w in wedges]);R=(Z*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);Path(f'work/707_{name}_relations.json').write_text(json.dumps({'relations':[[str(R[i,j])for i in range(16)]for j in range(6)]},indent=2)+'\n');print('EXACT_RANK6_PASS',name,flush=True)
