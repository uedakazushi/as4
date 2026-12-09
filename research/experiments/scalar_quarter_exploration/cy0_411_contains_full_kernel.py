import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code');sys.path.insert(0,'work')
from scalar_quarter_reduced_point_normal_core import *
from gaussian_unit_kernel import gaussian_unit_kernel
from rect_minor import rect_minor,ordered_det
rec=json.load(open('work/406_reduced_low_core.json'))['families'][1];co=s.symbols('z0:19');part=s.Matrix(rec['part']);N0=s.Matrix(rec['N']);u,v,w,t=s.symbols('u v w t');dp=s.symbols('d0:8');ff=s.symbols('f0:18');ch={co[11]:0,co[12]:0,co[14]:0,co[15]:0,co[16]:0,co[17]:0,co[18]:0,co[0]:1024*(1-s.I)*u,co[1]:1024*(1-s.I)*v,co[2]:1024*(1-s.I)*w,co[3]:1024*(1-s.I)*t};ch.update(dict(zip([co[j]for j in [4,5,6,7,8,9,10,13]],dp)));sol=(part+N0.T*s.Matrix(co)).subs(ch,simultaneous=True).applyfunc(s.expand);C=coefficient_matrix(list(sol[12:24]),list(sol[24:]));C[0,10]=C[10,0]=0;C[0,6]=1;C[6,0]=-1;G1=-s.I*a*a+u*c*c+2*v*c*d+w*d*d/2;G2=v*c*c+w*c*d+t*d*d;F=[sum(vv*m for vv,m in zip(ff[6*j:6*j+6],MON))for j in range(3)];U=[b*a+F[0],b*c+F[1],b*d+F[2],G1,G2];f=constraint(U,C);assert f[LOW,:]==s.zeros(175,1);variables=list(ff)+list(dp);R=f[HIGH,:].jacobian(variables).applyfunc(s.expand);assert(f[HIGH,:]-R*s.Matrix(variables)).applyfunc(s.expand)==s.zeros(81,1)
models=[('generic',{},[u,v,w,t],{u:2,v:3,w:5,t:7}),('special0',{u:0,v:0,w:1,t:0},[u,v,w,t],{}),('special1',{u:1,v:0,w:1,t:0},[u,v,w,t],{})]
records=[]
for name,change,pars,point in models:
 RR=R.subs(change,simultaneous=True).applyfunc(s.expand);NN=gaussian_unit_kernel(RR,pars);print('MODEL',name,'KERNEL',NN.rows,flush=True);n=NN.rows;rr,cc=rect_minor(RR,pars,point,26-n);md=ordered_det(RR[rr,cc],pars);free=[j for j in range(26)if j not in cc];NN=(NN[:,free].inv(method='DM')*NN).applyfunc(s.cancel);den=s.factor(s.lcm_list([s.denom(e)for e in NN]));NN=(den*NN).applyfunc(s.cancel).applyfunc(s.expand);print('CONSTRAINT_MINOR',md,'KERNEL_DEN',den,flush=True)
 # Full F solutions have exactly the effect of b->b+h, up to adding G1,G2 to each row.
 alpha=s.symbols('p0:'+str(n));values=NN.T*s.Matrix(alpha);Fs=[s.expand(sum(vv*m for vv,m in zip(values[6*j:6*j+6],MON)))for j in range(3)];g1=G1.subs(change);g2=G2.subs(change);ha=Fs[1].coeff(a,1).coeff(c,1);hc=Fs[0].coeff(a,1).coeff(c,1);hd=Fs[0].coeff(a,1).coeff(d,1);h=ha*a+hc*c+hd*d;res=[]
 for j,xv in enumerate([a,c,d]):
  rem=s.expand(Fs[j]-h*xv);sg=s.I*rem.coeff(a,2);rem=s.expand(rem-sg*g1);assert not rem.has(a)
  if name=='generic':scale=s.cancel(rem.coeff(c,2)/v)
  else:scale=rem.coeff(c,1).coeff(d,1)
  res.append(s.expand(rem-scale*g2))
 assert res==[0,0,0];print('ALL_F_ARE_SHIFT_PLUS_RELATION_GAUGE',name,flush=True)
 records.append({'name':name,'change':{str(k):str(vv)for k,vv in change.items()},'N':[[str(e)for e in row]for row in NN.tolist()],'free':free,'den':str(den),'rows':rr,'cols':cc,'det':str(md)})
Path('work/411_contains_full_kernel.json').write_text(json.dumps({'families':records},indent=2)+'\n')
