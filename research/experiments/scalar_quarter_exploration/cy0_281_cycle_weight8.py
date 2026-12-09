import json,itertools,time,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
j=json.load(open('work/281_cycle_polynomial_pf.json'));t=s.symbols('t:7');x=s.Symbol('x');a,b,p,d,e,f,g=t;field=s.QQ_I.frac_field(x);weights=[3,3,2,2,1,2,1];F=x*(p-f)*g-d*e;H=x*a*f-b*(p-d)
Q=[a*e+(x-1)*(p-d)*(p-f),x*a*g+(x-1)*d*(p-d),b*e+x*(x-1)*f*(p-f),b*g+(x-1)*d*f];targets=[s.expand(v*v*q)for q in Q for v in[p,d,f]];generators=[];labels=[]
for idx,v in enumerate(j['pf8']):
 poly=s.Poly(s.sympify(v),*t,domain=field)
 if poly.is_zero:continue
 ww={sum(a*b for a,b in zip(m,weights))for m in poly.monoms()};assert len(ww)==1
 if ww=={8}:generators.append(poly);labels.append(['pf8',idx])
for name,q,need in [('F',F,5),('H',H,3)]:
 for i,k in itertools.combinations_with_replacement(range(7),2):
  if weights[i]+weights[k]==need:generators.append(s.Poly(s.expand(q*t[i]*t[k]),*t,domain=field));labels.append([name,i,k])
ng=len(generators);allpol=generators+[s.Poly(z,*t,domain=field)for z in targets];mons=sorted(set(m for z in allpol for m in z.monoms()),reverse=True);mi={m:i for i,m in enumerate(mons)};data={}
for col,poly in enumerate(allpol):
 for m,c in poly.terms():
  if c:data.setdefault(mi[m],{})[col]=field.from_sympy(c)
D=DomainMatrix(data,(len(mons),len(allpol)),field);start=time.monotonic();print('shape',D.shape,'generators',ng,flush=True);rr,piv=D.rref();print('rank',len(piv),'target pivots',[k-ng for k in piv if k>=ng],'seconds',time.monotonic()-start,flush=True);assert all(k<ng for k in piv);R=rr.to_Matrix();W=s.zeros(ng,len(targets))
for i,k in enumerate(piv):
 for col in range(len(targets)):W[k,col]=s.cancel(R[i,ng+col])
WD=DomainMatrix.from_Matrix(W).convert_to(field);assert (D.extract(range(len(mons)),range(ng))*WD-D.extract(range(len(mons)),range(ng,len(allpol)))).is_zero_matrix
out=[]
for col,target in enumerate(targets):
 den=s.factor(s.lcm([s.denom(z)for z in W[:,col]]));print('target',col,'den',den,'support',sum(bool(z)for z in W[:,col]),flush=True);out.append({'target':str(target),'denominator':str(den),'combination':[str(z)for z in W[:,col]]})
Path('work/281_cycle_weight8.json').write_text(json.dumps({'generators':labels,'four_quadrics':list(map(str,Q)),'targets':out},indent=2)+'\n')
