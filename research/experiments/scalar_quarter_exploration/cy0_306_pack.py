import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
p={'constant_cases':json.load(open('work/306_constant.json')),'generic_cases':[]}
r=p['constant_cases'][4];W=[['0']*6 for _ in r['pfaffians']]
for line in open('work/306_basepoint_witness.txt'):
 a,b,q=line.rstrip().split('|');W[int(a)-1][int(b)-1]=q.replace('^','**')
r['witness']=W
for name,file,pars in [('outside','306_plane4_raw.json',s.symbols('z:1')),('tangent','306_plane4_tangent_raw.json',s.symbols('x y'))]:
 raw=json.load(open('work/'+file));N=s.Matrix(raw['kernel']);N=s.Matrix.vstack(*[(N.row(i)/s.gcd_list(list(N.row(i)))).applyfunc(s.cancel)for i in range(N.rows)]);symbols=sorted(set.union(*(v.free_symbols for v in N)),key=str);piv=list(DomainMatrix.from_Matrix(N).convert_to(s.QQ_I.frac_field(*symbols)).rref()[1]);p['generic_cases'].append({'name':name,'U':raw['U'],'kernel':[[str(v)for v in N.row(i)]for i in range(N.rows)],'kernel_pivot_columns':piv,'kernel_pivot_determinant':str(s.factor(N[:,piv].det())),'constraint_minor':json.load(open('work/306_'+name+'_constraint_minor.json'))})
Path('research_inputs/scalar_quarter_plane_four_points_complete_witness.json').write_text(json.dumps(p,indent=2)+'\n')
