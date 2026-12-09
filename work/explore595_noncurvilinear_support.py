exec(open('work/explore593_c0_finite_four_geometries.py').read().split('reports=[]')[0])
records=json.loads(Path('work/593_finite_four_geometry.json').read_text())
from itertools import product
words=list(product(range(4),repeat=4))
for rec in records:
 qs=[s.sympify(q,locals=dict(zip('abcd',Y)))for q in rec['quadrics']];B=list(map(tensor_quad,qs))+[s.I*v for v in K];pairs=list(combinations(range(12),2));W=s.Matrix.hstack(*[s.kronecker_product(B[j],B[k])-s.kronecker_product(B[k],B[j])for j,k in pairs]);ker=s.Matrix([[s.Rational(v)for v in row]for row in rec['kernel']]);WW=W*ker;support=[w for w,row in zip(words,WW.tolist())if any(row)]
 print(rec['name'],'MISSING',[a for a in range(4)if all(a not in w for w in support)],'COUNTS',[sorted({w.count(a)for w in support})for a in range(4)],flush=True)
 if rec['name']=='fat4_edim3':assert all(0 not in w for w in support)
