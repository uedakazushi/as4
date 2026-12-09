from pathlib import Path
import sys,struct,json,gzip,time
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();K=GaussianMultivariateFunctionField('q');ctx=K.context
def poly(s):
 a=list(map(int,s.split()));assert len(a)==a[0]+1
 return ctx.from_dict({(j,):fmpq(c)for j,c in enumerate(a[1:])if c})
def lift(p):return GaussianMultivariateFraction(K,p,K.polynomial_zero,K.polynomial_one,False)
f=Path('work/3868_generic_axis_M4_relations_pivot_relations.bin').open('rb')
def ui(n):
 b=f.read(n);assert len(b)==n;return int.from_bytes(b,'little')
assert ui(4)==0x4D345251
rels=[]
for _ in range(471):
 key=ui(8);nn=ui(4);dd={}
 for j in range(nn):
  row=ui(8);ss=f.read(ui(4)).decode();dd[row]=poly(ss)
 assert key in dd and dd[key];rels.append((key,dd))
assert not f.read(1)
D=json.loads(gzip.decompress(Path('work/3867_generic_axis_M4_data.json.gz').read_bytes()));keys=D['all_monomial_keys'];piv={r for r,d in rels};free=[k for k in keys if k not in piv];assert len(free)==24
print('FREE_BASIS',len(free),'all_v11_divisible',all((k>>44)&15 for k in free),flush=True)
assert all((k>>44)&15 for k in free)
coords={k:{j:K.one}for j,k in enumerate(free)}
for n,(k,dd)in enumerate(reversed(rels)):
 out={};pc=dd[k]
 for r,a in dd.items():
  if r==k:continue
  assert r in coords
  w=-lift(a)/lift(pc)
  for j,c in coords[r].items():out[j]=out.get(j,K.zero)+w*c
 coords[k]={j:c for j,c in out.items()if c}
 if n%50==0:print('BACKSUB',n,'seconds',time.monotonic()-st,flush=True)
def pack(c):return [str(c.real),str(c.den)]
out={'free_monomial_keys':free,'coordinates':{str(k):{str(j):pack(c)for j,c in d.items()}for k,d in coords.items()},'seconds':time.monotonic()-st}
Path('work/3869_generic_axis_M4_coordinates.json.gz').write_bytes(gzip.compress(json.dumps(out).encode(),mtime=0))
print('EXACT_COORDINATES_WRITTEN',len(coords),time.monotonic()-st,flush=True)
