import sys,json,sympy as s
from pathlib import Path
from itertools import product
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_x_full22 import exact_hilbert_from_coefficients
D=json.loads(Path('work/261_smooth_conic.json').read_text());r=D[0];B=s.Matrix([[s.sympify(v) for v in row] for row in r['B']]);ts=s.symbols('t:7');qs=list(map(s.sympify,r['quadrics']));Z=s.Matrix.hstack(*map(tensor_quad,qs),*K)
charts=[('nonisoA+', [0,0,1,(-1+s.I)/4]),('nonisoA-', [0,0,1,(-1-s.I)/4]),('nonisoB',[0,1,0,-s.Rational(1,2)]),('nonisoC',[1,0,0,0]),('nonisoD0',[0,0,0,0]),('nonisoD1',[0,0,0,1]),('nonisoDhalf',[0,0,0,-s.Rational(1,2)]),('isoA',[0,0,0,1]),('isoB00',[0,0,0,0]),('isoB10',[1,0,0,0]),('isoB01',[0,0,1,0]),('isoB11',[1,0,1,0])]
for name,pars in charts:
 sub=dict(zip(ts[:4],pars));sub.update({ts[4]:0,ts[6]:0,ts[5]:-s.Rational(1,2)-pars[3]} if name.startswith('noniso') else {ts[4]:-s.Rational(1,4),ts[6]:0,ts[5]:-pars[3]})
 C=B.subs(sub);print(name,'rank',C.rank(),'U',C[:4,:].rank(),'SS',C[:4,:4].rank(),flush=True)
 if C.rank()!=6 or C[:4,:].rank()!=4:continue
 F=(Z*C*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());R=R.T.rref()[0].T;rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k])) for i,j in product(range(4),repeat=2) if R[4*i+j,k]] for k in range(6)]
 dims,_=exact_hilbert_from_coefficients(rel,s.QQ_I,5);print('hilbert',dims,'R',R.T.tolist(),flush=True)
