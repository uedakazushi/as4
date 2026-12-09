"""Exact QQ certificates on v6=v11=0; finite-field pivot choice only."""
import sys,json,gzip,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();z=s.Symbol('z',real=True)
literal=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_x_line_squares.json.gz').read_bytes()))
N=s.Matrix([[s.sympify(c,locals={'z':z}) for c in row] for row in literal['basis']['polynomial_kernel']])
discovery=json.loads(gzip.decompress(Path('work/2611_x_line_quotient_square_discovery.json.gz').read_bytes()))
record=discovery['records'][0];assert record['character']==0
kept=discovery['kept'];assert kept==[0,1,2,3,4,5,7,8,9,10]
native=native_pfaffians(N[:,kept],(z,),());ctx=native['context'];g=ctx.gens();P=native['SS']
labels=[(6,0),(7,1),(8,0)]
targets=[P*g[j]**2*g[-1]**power for j,power in labels]
descriptors=record['source_descriptors'];rr=record['source_indices'];cc=record['pivot_columns'];mons=[tuple(m) for m in record['monomials']];lookup={mons[j]:k for k,j in enumerate(cc)}
def source(index):
 ix,j,power=descriptors[index];return native['pfaffian'](tuple(ix))*g[j]*g[-1]**power
sources=[source(j) for j in rr]
def row(p):
 out=[0]*len(cc)
 for m,c in p.to_dict().items():
  if tuple(m) in lookup:out[lookup[tuple(m)]]=c
 return out
A=fmpq_mat([row(p) for p in sources]).transpose();B=fmpq_mat([row(p) for p in targets]).transpose();print('ACTUAL_QUOTIENT_QQ_SOLVE',A.nrows(),A.ncols(),len(targets),time.monotonic()-start,flush=True)
X=A.solve(B,algorithm='dixon');assert A*X==B
identities=[]
for j,target in enumerate(targets):
 answer=ctx.constant(0);terms=[]
 for k,index in enumerate(rr):
  co=X[k,j]
  if co:answer+=co*sources[k];terms.append({'source':index,'coefficient':str(co)})
 assert answer==target;identities.append(terms);print('ACTUAL_ALL_PARAMETER_QUOTIENT_QQ_PASS',labels[j],len(terms),time.monotonic()-start,flush=True)
vs=s.symbols('v:10',real=True);ps=s.sympify(str(P).replace('^','**'),locals={**{str(t):t for t in vs},'z':z})
factor=vs[7]*vs[9]*(vs[1]-2*vs[4]-s.Rational(3,2)*vs[9])
assert s.expand(ps.subs({vs[6]:0,vs[8]:0})-factor)==0
report={'status':'PASS_ACTUAL_ALL_PARAMETER_QQ_QUOTIENT_IDENTITIES','scope':'On v6=v11=0 only, new necessities v7=v9=0 and z*v8²=0 on Punit rank6 locus. QuotientP after v7=v9zero factors v8*v10*(v1-2v4-3v10/2), hence nonzeroz impossible.','kept':kept,'source_descriptors':descriptors,'target_quotient_coordinates':labels,'identities':identities,'P_after_further_zero':str(factor),'seconds':time.monotonic()-start}
Path('work/2613_x_line_quotient_QQ_witnesses.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0))
print('PASS_ACTUAL_WHOLE_NONZERO_X_LINE_EMPTY_WITNESSES',time.monotonic()-start,flush=True)
