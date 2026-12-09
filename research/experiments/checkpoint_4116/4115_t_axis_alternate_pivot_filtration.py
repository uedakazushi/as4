from pathlib import Path
import json,time,sys
exec(compile(Path('work/4039_t_axis_exact_setup.py').read_text(),'original_axis_setup','exec'))
lit=json.load(open('work/4041_t_axis_exact_filtration.json'));aux=json.load(open('work/4040_t_axis_auxiliary_quadratic.json'))
from flint import fmpq

def decb(d):
 def pp(ls):return B.context.from_dict({(int(j),):fmpq(c)for j,c in ls})
 return GaussianMultivariateFraction(B,pp(d['real']),pp(d['imag']),pp(d['den']))
def dec4(v):return NativeQuadraticFraction(F,NativeQuadraticFraction(H,decb(v[0]),decb(v[1])),NativeQuadraticFraction(H,decb(v[2]),decb(v[3])))
bq,cq=dec4(aux['b']),dec4(aux['c']);Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
def lq(c):return NativeQuadraticFraction(Q,c,F.zero)
points=[[NativeQuadraticFraction(Q,dec4(a),dec4(b))for a,b in row]for row in lit['points']]
qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True);assert qroots;qm=int(qroots[0])
def sampleQ(c):return(sample(c.a)+qm*sample(c.b))%prime
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(12)]for i in range(16)]
W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
from apolar_native_quadratic_filtration import certify
print('ALTERNATE_REVERSE_PIVOTS_BEGIN',time.monotonic()-begin,flush=True)
result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']),pivot_priority='reverse');norms=result.pop('pivot_norms');assert len(norms)==197
report={'status':'PASS_GENERIC_ALTERNATE_REVERSE_PIVOTS_ONLY','pivot_priority':'reverse','sample':[prime,nm,imod,dm,em,qm],'points':lit['points'],'filtration':result,'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':lit['principal_Pf_norm'],'seconds':time.monotonic()-begin};Path('work/4115_t_axis_alternate_pivot_filtration.json').write_text(json.dumps(report,separators=(',',':'))+'\n');print('PASS_GENERIC_ALTERNATE_REVERSE_PIVOTS',report['seconds'],flush=True)
