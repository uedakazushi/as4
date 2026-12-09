import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
import sympy as s
from flint import nmod_mpoly_ctx,nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS
prime=1009;iv=next(j for j in range(prime) if j*j%prime==prime-1);params=s.symbols('x y z',real=True);loc=dict(zip(['x','y','z'],params));F=s.QQ.frac_field(*params);rec=json.load(open('work/1800_three_mixed_compact_unit_data.json'));K=[[F.from_sympy(s.sympify(co,locals=loc)) for co in row] for row in rec['kernel']];ctx=nmod_mpoly_ctx.get(tuple('v'+str(j) for j in range(9)),ordering='lex',modulus=prime);vs=ctx.gens();grid=[]
for options in [[1,2,3],[1,2,iv]]:
 for values in combinations_with_replacement(options,3):
  for sign in [1,-1]:
   t=(sign*values[0]%prime,values[1],values[2])
   if t not in grid:grid.append(t)
records=[];start=time.monotonic();print('FINITE_FIELD_GRID',prime,'i',iv,'count',len(grid),flush=True)
def fraction_mod(q):return int(q.numerator)*pow(int(q.denominator)%prime,-1,prime)%prime
for values in grid:
 def evaluate(co):
  def poly(pp):return sum(fraction_mod(q)*pow(values[0],m[0],prime)*pow(values[1],m[1],prime)*pow(values[2],m[2],prime) for m,q in pp.items())%prime
  return poly(co.numer)*pow(poly(co.denom),-1,prime)%prime
 C=[[ctx.constant(0) for j in range(12)] for k in range(12)]
 for row,(j,k) in enumerate(PAIRS):
  p=ctx.from_dict({tuple(int(l==n) for l in range(9)):value for n,co in enumerate(K[row]) if (value:=evaluate(co))});C[j][k]=p;C[k][j]=-p
 @lru_cache(None)
 def pf(ix):
  if not ix:return ctx.constant(1)
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),ctx.constant(0))
 P=pf(tuple(range(6)));src=[pf(ix) for ix in combinations(range(12),8)];src=[p for p in src if p];targets=[P*v for v in vs];mons=sorted({m for p in src+targets for m in p.to_dict()});mi={m:j for j,m in enumerate(mons)}
 def row(p):
  out=[0]*len(mons)
  for m,co in p.to_dict().items():out[mi[m]]=int(co)
  return out
 M=nmod_mat([row(p) for p in src],prime);E,rank=M.rref();piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)];T=[row(p) for p in targets];coef=nmod_mat([[rr[j] for j in piv]+[0]*(E.nrows()-rank) for rr in T],prime);R=nmod_mat(T,prime)-coef*E;r=R.rank();record={'values_mod_prime':values,'source_coefficient_rank':rank,'residual_image_rank':r}
 if r:
  rr,rrank=R.rref();cols=[next(j for j in range(rr.ncols()) if rr[k,j]) for k in range(rrank)];A=nmod_mat([[R[j,k] for k in cols] for j in range(9)],prime);AT,arank=A.transpose().rref();rows=[next(j for j in range(AT.ncols()) if AT[k,j]) for k in range(arank)];B=nmod_mat([[A[j,k] for k in range(r)] for j in rows],prime);A=A*B.inv();record['canonical_image_basis']=A.tolist()
  if r<=4:
   uc=nmod_mpoly_ctx.get(tuple('u'+str(j) for j in range(r)),ordering='lex',modulus=prime);u=uc.gens();linear=[sum((int(A[j,k])*u[k] for k in range(r)),uc.constant(0)) for j in range(9)];powers={(j,e):linear[j]**e for j in range(9) for e in range(4)};out=uc.constant(0)
   for m,co in P.to_dict().items():
    pp=uc.constant(int(co))
    for j,e in enumerate(m):
     if e:pp*=powers[j,e]
    out+=pp
   record['restricted_P']=str(out);record['P_zero_on_image']=not bool(out)
 records.append(record);print('GRID_FIBER',values,'rank',rank,'image',r,'Pzero',record.get('P_zero_on_image'),'seconds',round(time.monotonic()-start,2),flush=True);Path('work/1851_finite_field_special_fibers.json').write_text(json.dumps({'prime':prime,'i':iv,'scope':'Finite field discovery ONLY,no characteristiczero or global theorem.','fibers':records},indent=2)+'\n')
