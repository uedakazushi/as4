import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_quarter_three_commutators_complete import pf
j=json.load(open('certificates/scalar_quarter_four_point_projection_kernels_certificate.json'));r=next(r for r in j['all10_support_charts']if r['case']=='cycle');B=s.Matrix(r['B']);tt=s.symbols('t:7');x=s.Symbol('x');start=time.monotonic()
pp=[]
for idx,ix in enumerate(itertools.combinations(range(11),8)):
 pp.append(s.factor(pf(B.extract(ix,ix))))
 if idx%40==0:print('pf',idx,'seconds',time.monotonic()-start,flush=True)
Path('work/281_cycle_pf.json').write_text(json.dumps({'B':r['B'],'pf8':list(map(str,pp))},indent=2)+'\n')
print('pf_done',time.monotonic()-start,flush=True)
G=s.groebner([p for p in pp if p],*tt,domain=s.QQ_I.frac_field(x));print('GB seconds',time.monotonic()-start,len(G),flush=True)
for p in G:print(s.factor(p),flush=True)
Path('work/281_cycle_generic.json').write_text(json.dumps({'B':r['B'],'pf8':list(map(str,pp)),'GB':list(map(str,G))},indent=2)+'\n')
