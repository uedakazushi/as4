"""Expand a certified F4 matrix into QQ(t), then clear each row exactly.

Finite field calculations only select a nonsingular minor. The separate C
solver must verify every row over the integer polynomial ring.
"""
import sys,json,gzip,time,hashlib,math
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
start=time.monotonic();t=s.Symbol('t');B=GaussianMultivariateFunctionField(t)
T=t*t;A=T*T-25*T+36;BB=T*T-23*T+40
delta=B((T-4)*(4*T-7));mu0=B(-t*BB/(4*A));mu1=B(s.Rational(3,2)/A)
S0=B((T-4)*(T*T-8*T+10)/(2*A))+B(2*t*(T-4)*(T-8)/A)*mu0
S1=B(2*t*(T-4)*(T-8)/A)*mu1
path=Path('work/2373_filtered_field_matrix_cache.json.gz');cache=json.loads(gzip.decompress(path.read_bytes()))
def decode(q):
 n=B.context.from_dict({(e,):fmpq(c)for e,c in q['n']});d=B.context.from_dict({(e,):fmpq(c)for e,c in q['d']})
 return GaussianMultivariateFraction(B,n,B.polynomial_zero,d,False)
def dp(q):return{tuple(m):tuple(map(decode,c))for m,c in q}
sources=list(map(dp,cache['sources']));targets=list(map(dp,cache['targets']))
mons=sorted({m for q in sources+targets for m in q},key=lambda m:(-sum(m),m));mi={m:i for i,m in enumerate(mons)}
zero=(B.zero,)*4
def eta(q):a,b,c,d=q;return(b*delta,a,d*delta,c)
def rr(q):a,b,c,d=q;return(c*S0+d*S1*delta,c*S1+d*S0,a,b)
columns=[]
for j,q in enumerate(sources):
 variants=[q,{m:eta(c)for m,c in q.items()},{m:rr(c)for m,c in q.items()}]
 variants.append({m:eta(c)for m,c in variants[2].items()})
 for qq in variants:columns.append([co for m in mons for co in qq.get(m,zero)])
print('REGULAR_REPRESENTATION_READY',len(mons)*4,len(columns),'SECONDS',time.monotonic()-start,flush=True)
p=1000000181;at=3
def ep(poly):
 out=0
 for (e,),c in poly.to_dict().items():out=(out+int(c.numerator)*pow(int(c.denominator),-1,p)*pow(at,e,p))%p
 return out
def ev(c):return ep(c.real)*pow(ep(c.den),-1,p)%p
modrows=[[ev(col[i])for col in columns]for i in range(4*len(mons))]
def pivots(rows):
 red,rank=nmod_mat(rows,p).rref();out=[]
 for i in range(rank):out.append(next(j for j in range(red.ncols())if red[i,j]))
 return out
cols=pivots(modrows);rowids=pivots([[row[j]for row in modrows]for j in cols]);assert len(cols)==len(rowids)==168
print('FIXED_MATRIX_MODULAR_MINOR_SELECTED',len(cols),'SECONDS',time.monotonic()-start,flush=True)
rhs=[[co for m in mons for co in q.get(m,zero)]for q in targets]
metadata={'status':'PREPARED_NOT_SOLVED','rows':len(modrows),'columns':len(cols),'rhs':3,'selected_source_columns':cols,'selected_equation_rows':rowids,'monomials':[list(m)for m in mons],'prime':p,'evaluation_t':at,'cache_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'row_denominators':[]}
matrix=[];right=[]
for i in range(len(modrows)):
 entries=[columns[j][i]for j in cols]+[col[i]for col in rhs]
 common=B.polynomial_one
 for c in entries:common=common*(c.den//common.gcd(c.den))
 pp=[c.real*(common//c.den)for c in entries];integer=1
 for poly in pp:
  for c in poly.to_dict().values():integer=math.lcm(integer,int(c.denominator))
 scaled=[]
 for poly in pp:
  dd={mon:int(c*integer)for mon,c in poly.to_dict().items()};degree=max((m[0]for m in dd),default=-1);coeff=[dd.get((e,),0)for e in range(degree+1)];scaled.append(str(len(coeff))+('  '+' '.join(map(str,coeff))if coeff else ''))
 matrix.extend(scaled[:len(cols)]);right.extend(scaled[len(cols):]);metadata['row_denominators'].append({'polynomial':[[int(m[0]),str(c)]for m,c in common.to_dict().items()],'integer':str(integer)})
 if i%24==0:print('ROW_DENOMINATORS_CLEARED',i,'SECONDS',time.monotonic()-start,flush=True)
out=Path('work/2376_filtered_integer_polynomial_matrix.txt')
with out.open('w')as f:
 f.write(f'{len(modrows)} {len(cols)} 3\n'+' '.join(map(str,rowids))+'\n');f.write('\n'.join(matrix+right)+'\n')
metadata['integer_matrix_sha256']=hashlib.sha256(out.read_bytes()).hexdigest();metadata['integer_matrix_bytes']=out.stat().st_size
Path('work/2376_filtered_matrix_recipe.json').write_text(json.dumps(metadata,indent=2)+'\n')
print('FULL_INTEGER_POLYNOMIAL_MATRIX_READY','BYTES',out.stat().st_size,'SECONDS',time.monotonic()-start,flush=True)
