import sys,json,gzip,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();z=s.Symbol('z',real=True)
data=json.loads(gzip.decompress(Path('/workspace/work/as4-current/work/2607_recovered_x_line_basis.json.gz').read_bytes()))
N=s.Matrix([[s.sympify(c,locals={'z':z}) for c in row] for row in data['polynomial_kernel']])
kept=[j for j in range(12) if j not in (6,11)]
nn=native_pfaffians(N[:,kept],(z,),())
ctx=nn['context'];v=ctx.gens();local={str(g):s.Symbol(str(g),real=True) for g in v};out=[]
def factor(p):return str(s.factor(s.sympify(str(p).replace('^','**'),locals=local)))
print('P',factor(nn['SS']),flush=True)
for ix in itertools.combinations(range(6,12),2):
 p=nn['pfaffian'](tuple(range(6))+ix);f=factor(p);out.append({'indices':list(ix),'terms':len(p.to_dict()),'factor':f});print(ix,len(p.to_dict()),f,flush=True)
Path('work/2609_reduced_x_line_border_factors.json').write_text(json.dumps({'kept':kept,'P':str(nn['SS']),'border':out,'seconds':time.monotonic()-start},indent=2)+'\n')
