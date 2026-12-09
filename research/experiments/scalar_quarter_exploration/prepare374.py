from pathlib import Path
src=Path('work/cy0_371_direction_boundary_fast.py').read_text();i=src.index('models=[]');j=src.index('for name,U,pars,sample in models:')
block='''models=[]
t=s.Symbol('t')
def U(u,v,z):return[a*a,a*c,c*c+u*a*b+v*a*d,b*d,b*c+d*d+z*a*d]
def add(name,p):models.append(('R0_c_'+name,U(*p),[t],{t:2}))
add('A',(1,1,t))
add('B11',(1,0,1));add('B10',(1,0,0))
add('C11',(0,1,1));add('C10',(0,1,0))
add('D0',(0,0,0));add('D1',(0,0,1))
'''
Path('work/cy0_374_R0_c_square.py').write_text((src[:i]+block+src[j:]).replace('371_','374_'))
