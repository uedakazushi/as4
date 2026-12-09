import json,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');r,t,A,C,b,p,c,h,k,j=s.symbols('r s A C b p c h k j');loc=dict(zip(map(str,v),v));loc.update({'r':r,'s':t});data=json.loads(Path('work/1419_lambda3_D9_linear_module_report.json').read_text());su={v[2]:b,v[3]:p,v[4]:2*c+A,v[5]:c,v[8]:2*h+C,v[9]:k,v[10]:h,v[13]:j};forms=[s.expand(s.sympify(q,locals=loc).subs(su,simultaneous=True))for q in data['original_forms']];xx=[p,c,k,j,A,C,b,h];M=s.Matrix([[s.diff(q,x)for x in xx]for q in forms]);K=s.QQ.frac_field(r,t);E,piv=DM.from_Matrix(M).convert_to(K).rref(method='FF');EM=E.to_Matrix();free=[z for z in range(8)if z not in piv];solutions={}
for row,idx in enumerate(piv):
 q=s.factor(-sum(EM[row,f]*xx[f]for f in free));solutions[str(xx[idx])]=str(q);print('NEW_MODULE_SOLUTION',xx[idx],q,flush=True)
Path('work/1422_lambda3_D9_linear_axis_coordinates_report.json').write_text(json.dumps({'scope':'ExactQQ(r,s)allnecessarylinearconditions;lowdenboundariesopen','free':[str(xx[f])for f in free],'solutions':solutions},indent=2)+'\n')
