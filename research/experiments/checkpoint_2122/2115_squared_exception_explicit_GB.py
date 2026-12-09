import json,sys,math
from pathlib import Path
ns={};exec(Path('work/2107_squared_residual_squares.py').read_text().split('reports=[]')[0],ns);R=ns['R'];s=ns['s'];q=R.gens[-1];g=q*q+8*q+8;v=R.gens;sub={0:-2*v[7],1:R.one,2:-2*v[7],3:-2*v[9],4:2*R.one,6:-v[9],10:-s.Rational(3,2)*q-2}
def reduce_parameter(pp):return pp.rem(g)
def substitute(pp):
 for j,value in sub.items():pp=pp.compose(v[j],value)
 return reduce_parameter(pp)
remainders=[(ix,substitute(pp)) for ix,pp in enumerate(ns['raw'].values()) if substitute(pp)];print('EXPLICIT_GB_ORIGINAL_SOURCE_CONTROL',len(remainders),[(i,str(pp)) for i,pp in remainders[:3]],flush=True)
P=substitute(ns['P0']);sat=reduce_parameter(q*(q+1)*(q+2)*P);print('EXPLICIT_P',P,'SAT',sat,flush=True)
print('SQUARE_CONTROL',all(not substitute(pp) for pp in ns['targets']),flush=True)
