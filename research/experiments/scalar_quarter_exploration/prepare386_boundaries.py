from pathlib import Path
src=Path('work/cy0_374_R0_c_square.py').read_text();i=src.index('models=[]');j=src.index('for name,U,pars,sample in models:');block='''p,q,r,k=s.symbols('p q r k')
flags=[('cdb',[c,d-b],b,[0,1,1]),('bcd',[b,c-d],c,[1,0,1]),('bd',[b,d],c,[1,0,0]),('bc',[b,c],d,[0,0,1]),('generic',[c-b,d-k*b],b,[1,k,1+k*k])]
models=[]
P=[c*c,b*d,b*c+d*d]
for name,W,comp,alpha in flags:
 for tag,tt,uu in [('A',alpha,[p,q,r]),('B',[p,q,r],[0,0,0])]:
  U=[a*W[0],a*W[1]]+[s.expand(f+tv*a*a+uv*a*comp)for f,tv,uv in zip(P,tt,uu)]
  models.append(('R0_free_'+name+'_'+tag,U,[p,q,r,k],{p:2,q:3,r:5,k:2}))
''';Path('work/cy0_386_R0_squarefree_boundary_models.py').write_text((src[:i]+block+src[j:]).replace('374_','386_'))
