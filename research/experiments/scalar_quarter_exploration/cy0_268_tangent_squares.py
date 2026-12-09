import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_quarter_three_commutators_complete import pf
out=[]
for r in json.load(open('work/268_tangent_kernels.json')):
 B=s.Matrix(r['B']);tt=s.symbols('t:'+str(r['kernel_dimension']));pp6=[s.factor(pf(B.extract(I,I)))for I in itertools.combinations(range(1,10),6)];vs=sorted(B.free_symbols,key=str);g=s.groebner([p for p in pp6 if p],*vs,extension=s.I)
 Bs=B.subs(dict(zip(tt,[1,2,3,4,5,6,7])));print(r['case'],'generic ranks',Bs.rank(),Bs[:4,:].rank(),'without a²',Bs[1:,1:].rank(),'a² obstruction ideal',list(g),flush=True)
 out.append({'case':r['case'],'square_complement6pf_ideal':list(map(str,g))})
Path('work/268_tangent_squares.json').write_text(json.dumps(out,indent=2)+'\n')
