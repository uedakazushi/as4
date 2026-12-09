import json,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
v=s.symbols('v:15');x=s.symbols('x:12');R,*rv=ring(list(x),s.QQ);data=json.loads(Path('research_inputs/scalar_quarter_finite_three_simple_lambda3_monomial_S3.json').read_text());lx=dict(zip(map(str,x),x));lv=dict(zip(map(str,v),v));images={j:R.from_expr(s.sympify(p,locals=lx))for j,p in zip(data['free_original_indices'],data['old_free_coordinates'])};D=images[2]+images[7];C=images[8]-2*images[10];A=images[4]-2*images[5];L=images[0]*(A-C+4*images[13])+2*(images[1]-images[6])*images[2]
def act(p,a):
 out=R.zero
 for m,c in p.terms():
  mm=[0]*12
  for j,e in enumerate(m):mm[a['maps'][j]]+=e;c*=a['signs'][j]**e
  out+=R.from_dict({tuple(mm):c})
 return out
coords=[s.sympify(p,locals=lv)for p in data['new_coordinates']];out=[]
for a in data['actions']:
 if act(D,a)in(D,-D):
  image=s.factor(act(L,a).as_expr().subs(dict(zip(x,coords)),simultaneous=True));mod=s.factor(image.subs(v[7],-v[2]));print('D_STABILIZER',a['permutation'],'L=',mod,flush=True);out.append({'permutation':a['permutation'],'L_on_Dzero':str(mod)})
Path('work/1366_lambda3_Dzero_linear_symmetry_report.json').write_text(json.dumps(out,indent=2)+'\n')
