import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_quarter_three_commutators_complete import pf
out=[]
for rec in json.load(open('work/270_line1_other_axes.json')):
 name=rec['case']+str(rec['support']);B=s.Matrix(rec['B']);tt=s.symbols('t:'+str(rec['kernel_dimension']));reason='open'
 mm=[s.factor(B.extract(range(4),I).det())for I in itertools.combinations(range(10),4)]
 if not any(mm):reason='symmetric_rank'
 else:
  pp8=[s.factor(pf(B.extract(I,I)))for I in itertools.combinations(range(10),8)];gb=s.groebner([p for p in pp8 if p],*tt,extension=s.I)
  if all(gb.reduce(s.expand(m*m))[1]==0 for m in mm):reason='rank6_forces_symmetric_rank'
  elif rec['case'].startswith('square'):
   pp6=[pf(B.extract(I,I))for I in itertools.combinations(range(1,10),6)]
   if all(gb.reduce(s.expand(p*p))[1]==0 for p in pp6):reason='square_relation'
  print(name,'Pf8',list(gb),flush=True)
 print(name,reason,flush=True);out.append({'case':rec['case'],'support':rec['support'],'reason':reason});Path('work/270_line1_other_obstructions.json').write_text(json.dumps(out,indent=2)+'\n')
