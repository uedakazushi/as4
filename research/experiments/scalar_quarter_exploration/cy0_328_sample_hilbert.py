import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
xx=s.symbols('xi:10');F=s.Matrix(json.loads(Path('work/328_c100_F.json').read_text()));pt=dict.fromkeys(xx,0);pt.update({xx[2]:1,xx[7]:1,xx[8]:1});FF=F.subs(pt);R=FF.T.rref()[0][:6,:];D=s.Matrix.vstack(*[v.T for v in R.nullspace()]);out={}
for name,rows in [('A',R),('dual',D)]:
 rel=[[(k//4,k%4,s.QQ_I.from_sympy(v))for k,v in enumerate(rows[j,:])if v!=0]for j in range(rows.rows)];dims,report=hilbert(rel,s.QQ_I,7 if name=='A'else 5);out[name]={'dimensions':dims,'report':report};print(name,dims,flush=True)
Path('work/328_sample_hilbert.json').write_text(json.dumps(out,indent=2)+'\n')
