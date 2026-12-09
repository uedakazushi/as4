import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
xx=s.symbols('xi:10');x,y,z=s.symbols('x y z');F=s.Matrix(json.loads(Path('work/328_c100_F.json').read_text()));pt=dict.fromkeys(xx,0);pt.update({xx[2]:x,xx[3]:y,xx[5]:z,xx[7]:1,xx[8]:1,xx[0]:-x*z});FF=F.subs(pt,simultaneous=True).applyfunc(s.expand);K=GaussianField([x,y,z]);rel=[[(k//4,k%4,K.from_sympy(v))for k,v in enumerate(FF[:,j])if v!=0]for j in range(11)];dims,report=hilbert(rel,K,5);print('DIMENSIONS',dims,flush=True);Path('work/328_component5_hilbert.json').write_text(json.dumps({'dims':dims,'report':report,'F':[[str(v)for v in row]for row in FF.tolist()]},indent=2)+'\n')
