from pathlib import Path
src=Path('work/cy0_391_R1_squarefree_boundaries.py').read_text();i=src.index('models=[]');j=src.index('for name,U,pars,sample in models:');head=src[:i];block='''models=[]
def add(name,U):models.append(('R1_'+name,U,[p,q,r,k,h,t,u,v,w,x,y],{p:2,q:3,r:5,k:2,h:3,t:7,u:11,v:13,w:17,x:19,y:23}))
alpha=[k*h,k+h*h,h+k*k]
add('cB_k0p0',[f.subs(k,0)for f in F('c',[0,q,r],[0,0,0])])
add('bA_L1_k0',[s.expand(f.subs(k,0))for f in F('b',alpha,[0,h*h*p,r])])
add('bA_V0_extra',[s.expand(f.subs(k,-h*h))for f in F('b',alpha,[p,0,-h*p])])
for name,B in [('q0',[p,0,r]),('r0',[p,q,0])]:add('bA_exception_'+name,[s.expand(f.subs({k:-1,h:-1},simultaneous=True))for f in F('b',alpha,B)])
add('bB_p0q1_rk',F('b',[0,1,k],[0,0,0]))
add('bB_p0q1_hr1',F('b',[0,h,1],[0,0,0]))
add('bB_p0q1_k0',[s.expand(f.subs(k,0))for f in F('b',[0,1,r],[0,0,0])])
add('bB_p0q0r1_k0',[s.expand(f.subs(k,0))for f in F('b',[0,0,1],[0,0,0])])
add('bB_p0q0r1_V0',[s.expand(f.subs(k,-h*h))for f in F('b',[0,0,1],[0,0,0])])
add('cd_D_t0',F('cd',[0,p,1],[0,0,0]));add('cd_D_vx0',F('cd',[1,0,0],[0,0,0]))
''';Path('work/cy0_392_R1_squarefree_corners.py').write_text(head+block+src[j:].replace('391_','392_'))
