import json,time
from pathlib import Path
import sympy as s
start=time.monotonic();x,y,r,t=s.symbols('x y r t',real=True);data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS.json').read_text());powers=[(32,4,5),(8,2,2),(16,2,2),(4,2,3),(16,2,2),(8,2,1),(16,1,2),(32,1,1),(8,2,2),(16,0,0),(4,1,1),(1,0,0)];records=[]
for j,(num,(c,A,B))in enumerate(zip(data['numerators'],powers)):
 p=s.Poly(s.expand(s.sympify(num,locals={'x':x,'r':r})*(x-r)**A*(x+r)**B),r,domain=s.QQ.poly_ring(x));even=s.Integer(0);odd=s.Integer(0)
 for(k,),co in p.terms():
  if k%2:odd+=co*(x*x-4*y)**(k//2)
  else:even+=co*(x*x-4*y)**(k//2)
 den=c*(4*y)**(A+B);aa=s.cancel(odd*y/den);bb=s.cancel((even-odd*y*y)/den);out=s.cancel(aa*t+bb)
 orig=s.sympify(data['numerators'][j],locals={'x':x,'r':r})/s.sympify(data['denominators'][j],locals={'x':x,'r':r});K=s.QQ.frac_field(x,y);f=s.Poly(r*r-x*x+4*y,r,domain=K);diff=s.together(orig-out.subs(t,y+r/y)).as_numer_denom()[0];assert s.Poly(diff,r,domain=K).rem(f).is_zero
 records.append({'index':j,'A':str(aa),'B':str(bb),'formula':str(out)});print('GLOBAL_AFFINE_COMPACT',j,'A',s.factor(aa),'B',s.factor(bb),flush=True)
assert s.cancel(s.sympify(records[10]['A'],locals={'x':x,'y':y})-1)==0 and records[10]['B']=='0'
Path('work/2797_global_affine_coordinates.json').write_text(json.dumps({'status':'EXACT_SURFACE_AFFINE_IN_U10_PRESENTATION_ON_Y_NONZERO','coordinates':records,'root_equation':'y**2*(t-y)**2-x**2+4*y','scope':'Exact representation of the already proved explicit family; necessity for all original candidates remains open.','seconds':time.monotonic()-start},indent=2)+'\n');print('GLOBAL_AFFINE_SURFACE_PRESENTATION_PASS',time.monotonic()-start,flush=True)
