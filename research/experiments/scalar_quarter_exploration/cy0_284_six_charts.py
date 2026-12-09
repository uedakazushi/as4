import json,sympy as s
from pathlib import Path
x,y=s.symbols('x y');z=s.symbols('z:10');j=json.load(open('work/284_six_implicit.json'));B=s.Matrix(j['B12']);L=list(map(s.sympify,j['constraints']));h=s.Matrix([[1,1,1,1,x,y]+[0]*6]);out=[]
sub={z[4]:-(y-x)/(y-1)*(z[1]/x+z[2]+y*z[3]/x+z[5]-y*z[9]),z[6]:-((x-1)*z[5]+(y-x)*z[9])/(y-1),z[8]:((x-1)*z[1]-(y-x)*z[3])/(x*(y-1))}
for name,params,su,expected in [('y_ne_1',{},sub,7),('y1_x_ne_1',{y:1},{z[3]:-z[1],z[2]:0,z[9]:z[5]},7),('x_y_1',{x:1,y:1},{},10)]:
 BB=B.subs(params).subs(su,simultaneous=True).applyfunc(s.cancel);assert all(s.cancel(q.subs(params).subs(su,simultaneous=True))==0 for q in L);assert (h.subs(params)*BB).applyfunc(s.cancel)==s.zeros(1,12)
 free=[v for v in z if v not in su];assert len(free)==expected;T=s.zeros(12,11)
 for k in range(11):T[k+1,k]=1
 for k,v in enumerate([1,1,1,x,y]):T[0,k]=-s.sympify(v).subs(params)
 assert (BB-T*BB[1:,1:]*T.T).applyfunc(s.cancel)==s.zeros(12)
 print(name,'free',free,'denominators',sorted(set(str(s.factor(s.denom(q)))for q in BB if q)),flush=True)
 out.append({'case':name,'parameter_substitution':{str(k):str(v)for k,v in params.items()},'coefficient_substitution':{str(k):str(v)for k,v in su.items()},'free_variables':list(map(str,free)),'B11':BB[1:,1:].tolist()})
Path('work/284_six_charts.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
