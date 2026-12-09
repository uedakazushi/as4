from pathlib import Path
src=Path('work/cy0_374_R0_c_square.py').read_text();i=src.index('models=[]');j=src.index('for name,U,pars,sample in models:');block='''p,q,r,k,h,t,u,v,w,x,y=s.symbols('p q r k h t u v w x y')
P=[c*d,b*c+d*d,b*d+c*c]
def F(flag,T,B):
 if flag=='b':W=[c-k*b,d-h*b];comp=b
 elif flag=='c':W=[b,d-k*c];comp=c
 elif flag=='cd':W=[c,d];comp=b
 return[a*W[0],a*W[1]]+[s.expand(f+tv*a*a+bv*a*comp)for f,tv,bv in zip(P,T,B)]
alpha=[k*h,k+h*h,h+k*k];ac=[k,k*k,1];models=[]
def add(name,U):models.append(('R1_'+name,U,[p,q,r,k,h,t,u,v,w,x,y],{p:2,q:3,r:5,k:2,h:3,t:7,u:11,v:13,w:17,x:19,y:23}))
add('bfull_L0',F('b',[t,v,k*v-h*t],[u,w,y]))
for tag,par in [('A_g0',{q:k*k*r}),('A_f0',{q:k*p})]:add('c_'+tag,[s.expand(f.subs(par,simultaneous=True))for f in F('c',ac,[p,q,r])])
for tag,par in [('B_f0',{p:k*r}),('B_g0',{q:k*k*r})]:add('c_'+tag,[s.expand(f.subs(par,simultaneous=True))for f in F('c',[p,q,r],[0,0,0])])
add('bA_L1',F('b',alpha,[k*h*p,(k+h*h)*p,r]))
add('bA_L2',F('b',alpha,[p,(k+h*h)*q,(h+k*k)*q]))
add('bA_V0q0',[s.expand(f.subs(k,-h*h))for f in F('b',alpha,[p,0,r])])
add('bA_exception',[s.expand(f.subs({k:-1,h:-1},simultaneous=True))for f in F('b',alpha,[p,q,r])])
add('bB_p0q1',F('b',[0,1,r],[0,0,0]));add('bB_p0q0r1',F('b',[0,0,1],[0,0,0]));add('bB_L3',F('b',[k*h*p,q,(h+k*k)*p],[0,0,0]))
add('cd_A',F('cd',[0,0,p],[1,q,r]));add('cd_B',F('cd',[1,q,r],[0,0,p]));add('cd_C',F('cd',[0,v,x],[0,w,y]));add('cd_D',F('cd',[t,v,x],[0,0,0]))
''';Path('work/cy0_391_R1_squarefree_boundaries.py').write_text((src[:i]+block+src[j:]).replace('374_','391_').replace('F.inv()*N',"F.inv(method='DM')*N").replace("F=N[:,free];print('FREE_MINOR'","rr0,cc0=rect_minor(Rc,pars,point,55-n);free=[j for j in range(55)if j not in cc0];F=N[:,free];print('FREE_MINOR'"))
