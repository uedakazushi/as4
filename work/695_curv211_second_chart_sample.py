exec(open('work/687_curv211_candidate_relations.py').read().split('aa,tt,bb,ee=')[0])
v=[s.Integer(0)]*18
for j,c in{0:s.Rational(1,2),1:1,2:1,3:s.Rational(-1,4),7:1,8:2,9:-2,10:1,13:-4,15:s.Rational(-1,2),16:s.Integer(5),17:1}.items():v[j]=s.sympify(c)
C=s.zeros(12)
for(a,b),co in zip(combinations(range(12),2),N*s.Matrix(v)):C[a,b]=co;C[b,a]=-co
assert C[:6,:6].det()!=0 and C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:]==s.zeros(6)
Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q,locals=dict(zip('abcd',Y))))for q in rec['quadrics']],*[s.I*w for w in wedges]);R=(Z*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);Path('work/695_curv211_sample_relations.json').write_text(json.dumps({'relations':[[str(R[i,j])for i in range(16)]for j in range(6)]},indent=2)+'\n');print('SAMPLE_EXACT_RANK6_PASS',flush=True)
for j in range(6):print(' + '.join('('+str(R[i,j])+')'+''.join('abcd'[x]for x in divmod(i,4))for i in range(16)if R[i,j]),flush=True)
