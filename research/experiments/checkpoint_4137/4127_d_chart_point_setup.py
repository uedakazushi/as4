from pathlib import Path
import json,time,sys
exec(compile(Path('work/4039_t_axis_exact_setup.py').read_text(),'original_axis_setup','exec'))
lit=json.load(open('work/4100_generic_d_chart_exact_filtration.json'));aux=json.load(open('work/4100_generic_d_chart_point_quadratic.json'))
from flint import fmpq

def decb(d):
 def pp(ls):return B.context.from_dict({(int(j),):fmpq(c)for j,c in ls})
 return GaussianMultivariateFraction(B,pp(d['real']),pp(d['imag']),pp(d['den']))
def dec4(v):return NativeQuadraticFraction(F,NativeQuadraticFraction(H,decb(v[0]),decb(v[1])),NativeQuadraticFraction(H,decb(v[2]),decb(v[3])))
bq,cq=dec4(aux['b']),dec4(aux['c']);Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
def lq(c):return NativeQuadraticFraction(Q,c,F.zero)
points=[[NativeQuadraticFraction(Q,dec4(a),dec4(b))for a,b in row]for row in lit['points']]
