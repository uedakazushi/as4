import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_quarter_three_commutators_complete import pf
r=next(r for r in json.load(open('work/277_four_points_fast.json'))if r['case']=='path');B=s.Matrix(r['B']);tt=s.symbols('t:7');start=time.monotonic();pp=[s.factor(pf(B.extract(I,I)))for I in itertools.combinations(range(11),8)];print('pfaffians',time.monotonic()-start,flush=True);G=s.groebner([p for p in pp if p],*tt,extension=s.I);print('GB',time.monotonic()-start,len(G),flush=True);print(list(G),flush=True)
mm=[s.factor(B.extract(range(5),I).det())for I in itertools.combinations(range(11),5)];print('minors',time.monotonic()-start,flush=True);bad=[m for m in mm if G.reduce(s.expand(m*m))[1]!=0];print('unexplained_squared_minors',len(bad),flush=True)
Path('work/277_path_rank.json').write_text(json.dumps({'case':'path','GB':list(map(str,G)),'symmetric5_minors':len(mm),'not_in_ideal_after_squaring':list(map(str,bad))},indent=2)+'\n')
