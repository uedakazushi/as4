import sys,json,time
sys.path.insert(0,'code')
import sympy as s
from functools import lru_cache
from itertools import combinations
from flint import fmpq,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from local_multivariate_laurent import LocalField,LocalPoly
from scalar_quarter_fixed_projection_kernel import PAIRS
name=sys.argv[1];source=json.load(open('certificates/scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json'));source['families']+=json.load(open('work/1804_support_atlas.json'))['families'];rec=next(r for r in source['families'] if r['name']==name);rec=json.load(open('work/1800_'+name+'_compact_unit_data.json'));params=s.symbols(' '.join(rec['parameters']),real=True,seq=True);loc=dict(zip(rec['parameters'],params));allowed={j for j,p in enumerate(params) if str(p) in rec['inverted_parameters']};allowed=set(range(len(params))) if len(sys.argv)>2 and sys.argv[2]=='all' else allowed;F=s.QQ.frac_field(*params);kernel=[[F.from_sympy(s.sympify(c,locals=loc)) for c in row] for row in rec['kernel']]
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j) for j in range(9)]+list(map(str,params))),ordering='lex');gens=ctx.gens();den_clear=[0]*len(params)
for row in kernel:
 for co in row:
  assert len(co.denom)==1
  mon=next(iter(co.denom));assert all(not e or j in allowed for j,e in enumerate(mon))
  den_clear=[max(a,b) for a,b in zip(den_clear,mon)]
C=[[ctx.constant(0) for j in range(12)] for k in range(12)]
for row,(j,k) in enumerate(PAIRS):
 terms={}
 for n,co in enumerate(kernel[row]):
  dm,dc=next(iter(co.denom.items()))
  for pm,nc in co.numer.items():
   mon=tuple(int(l==n) for l in range(9))+tuple(e+a-b for e,a,b in zip(pm,den_clear,dm));coef=nc/dc
   qq=fmpq(int(coef.numerator),int(coef.denominator));terms[mon]=terms.get(mon,fmpq(0))+qq
 value=ctx.from_dict(terms);C[j][k]=value;C[k][j]=-value
print(name,'NATIVE_C_READY','den',den_clear,flush=True)
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),ctx.constant(0))
P=pf(tuple(range(6)));sources=[]
for i,ix in enumerate(combinations(range(12),8)):
 pp=pf(ix)
 if pp:
  raw=pp;terms=pp.to_dict();shift=(0,)*9+tuple(min(m[9+j] for m in terms) if j in allowed else 0 for j in range(len(params)))
  if any(shift):
   factor=ctx.from_dict({shift:1});pp=pp//factor;assert pp*factor==raw
  sources.append(pp)
 if i%100==0:print(name,'NATIVE_PF',i,flush=True)
targets=[P*g for g in gens[:9]];G=LocalField(params,allowed)
def group(pp,degree):
 dd={}
 for mon,co in pp.to_dict().items():
  wm,pm=mon[:9],mon[9:];assert sum(wm)==degree
  block=dd.setdefault(wm,{});block[pm]=block.get(pm,fmpq(0))+co
 return {wm:LocalPoly(G,G.context.from_dict(value)) for wm,value in dd.items()}
source_rows=[group(pp,4) for pp in sources];target_rows=[group(pp,4) for pp in targets];psrow=group(P,3);mons=sorted({m for row in source_rows+target_rows for m in row});mi={m:j for j,m in enumerate(mons)}
def monunit(poly):return len(poly)==1 and all(not e or j in allowed for j,e in enumerate(poly.monoms()[0]))
def unit(co):return not co.imag and monunit(co.real)
import math
normalization_count=0
def primitive_integer_row(row,initial=False):
 global normalization_count
 if not row:return row
 assert all(co.den_exp==G.zero_exp for co in row.values())
 if initial:
  numeric_lcm=1
  for co in row.values():
   for cc in co.num.coeffs():numeric_lcm=math.lcm(numeric_lcm,int(cc.denominator))
  if numeric_lcm!=1:row={j:co*numeric_lcm for j,co in row.items()}
 common=None;numeric_gcd=0
 for co in row.values():
  mon=co.num.term_content().monoms()[0]
  common=mon if common is None else tuple(min(a,b) for a,b in zip(common,mon))
  for cc in co.num.coeffs():
   assert int(cc.denominator)==1
   numeric_gcd=math.gcd(numeric_gcd,abs(int(cc.numerator)))
   if numeric_gcd==1:break
  if numeric_gcd==1 and not any(common):break
 assert numeric_gcd
 if numeric_gcd!=1 or any(common):
  divisor=LocalPoly(G,G.power(common)*numeric_gcd)
  assert unit(divisor)
  row={j:co/divisor for j,co in row.items()};normalization_count+=1
  assert all(co.den_exp==G.zero_exp for co in row.values())
 return row
rows=[primitive_integer_row({mi[m]:co for m,co in row.items()},initial=True) for row in source_rows];units=[{j for j,co in row.items() if unit(co)} for row in rows];targetrows=[{mi[m]:co for m,co in row.items()} for row in target_rows];start=time.monotonic();piv=[];print(name,'START',len(rows),len(mons),'den_clear',den_clear,flush=True)
for rank in range(min(len(rows),len(mons))):
 candidate=None
 for i in range(rank,len(rows)):
  for j in units[i]:
   co=rows[i][j];mon=co.num.monoms()[0];cost=sum(abs(a-b) for a,b in zip(mon,co.den_exp));bits=abs(int(next(iter(co.num.to_dict().values())).numerator)).bit_length();key=(cost,bits,len(rows[i]),i,j)
   if candidate is None or key<candidate:candidate=key
 if candidate is None:break
 _,_,_,i,j=candidate;assert j not in piv
 rows[rank],rows[i]=rows[i],rows[rank];units[rank],units[i]=units[i],units[rank]
 original_pivot=rows[rank];co=original_pivot[j];assert unit(co);prow={k:value/co for k,value in original_pivot.items()};rows[rank]=prow
 for other in range(rank+1,len(rows)):
  if j not in rows[other]:continue
  old=rows[other];factor=old[j];row={k:co*value for k,value in old.items()}
  for k,value in original_pivot.items():
   new=row.get(k,G.zero)-factor*value
   if new:row[k]=new
   else:row.pop(k,None)
  rows[other]=primitive_integer_row(row);units[other]={k for k,value in rows[other].items() if unit(value)}
  if time.monotonic()-start>180:raise TimeoutError('Bounded primitive fractionfree coefficient Gaussian')
 piv.append(j)
 if len(piv)%25==0:print(name,'UNIT_RANK',len(piv),'seconds',round(time.monotonic()-start,2),'primitive_normalizations',normalization_count,flush=True)
 if time.monotonic()-start>180:print(name,'BOUNDED_PIVOT_STOP',flush=True);break
print(name,'UNIT_REDUCTION',len(piv),'residual_sources',sum(bool(r) for r in rows[len(piv):]),'seconds',round(time.monotonic()-start,2),flush=True)
for target in targetrows:
 for rank,j in enumerate(piv):
  if j not in target:continue
  factor=target[j]
  for k,value in rows[rank].items():
   new=target.get(k,G.zero)-factor*value
   if new:target[k]=new
   else:target.pop(k,None)
assert all(monunit(co.den) for row in targetrows for co in row.values())
# Independent arithmetic comparison with the previously validated Gaussian fraction backend.
LG=G;GG=GaussianMultivariateFunctionField(*params)
def complex_image(c):return GaussianMultivariateFraction(GG,c.num,GG.polynomial_zero,c.den,False)
values=[LG.one,LG(-2)]+[LocalPoly(LG,t+1) for t in LG.context.gens()]
divisors=[LG.one,LG(-2)]
for j in allowed:
 exp=tuple(int(k==j) for k in range(len(params)))
 values.extend([LocalPoly(LG,LG.polynomial_one,exp),LocalPoly(LG,LG.context.gen(0)+1,tuple(2*e for e in exp))])
 divisors.extend([LocalPoly(LG,LG.context.gen(j)),LocalPoly(LG,LG.polynomial_one,exp)])
checks=0
for aa in values:
 for bb in values:
  assert complex_image(aa+bb)==complex_image(aa)+complex_image(bb)
  assert complex_image(aa-bb)==complex_image(aa)-complex_image(bb)
  assert complex_image(aa*bb)==complex_image(aa)*complex_image(bb);checks+=3
 for bb in divisors:
  assert complex_image(aa/bb)==complex_image(aa)/complex_image(bb);checks+=1
print(name,'INDEPENDENT_COEFFICIENT_CONTROLS',checks,'PASS',flush=True)
targetrows=[{j:complex_image(c) for j,c in row.items()} for row in targetrows];psrow={mon:complex_image(c) for mon,c in psrow.items()};G=GG

# Find and verify the residual-image column space over the fraction field.
echelon=[];basis=[];pivotrows=[]
for col in range(len(mons)):
 vec=[row.get(col,G.zero) for row in targetrows];original=list(vec)
 for pivot,e in zip(pivotrows,echelon):
  factor=vec[pivot]
  if factor:vec=[a-factor*b for a,b in zip(vec,e)]
 if any(vec):
  pivot=next(j for j,c in enumerate(vec) if c);factor=vec[pivot];echelon.append([c/factor for c in vec]);pivotrows.append(pivot);basis.append(original)
 if len(basis)==9:break
r=len(basis);print(name,'RESIDUAL_IMAGE_RANK',r,'seconds',round(time.monotonic()-start,2),flush=True)
# Every original residual column is checked in the displayed echelon span.
for col in range(len(mons)):
 vec=[row.get(col,G.zero) for row in targetrows]
 for pivot,e in zip(pivotrows,echelon):
  factor=vec[pivot]
  if factor:vec=[a-factor*b for a,b in zip(vec,e)]
 assert not any(vec)
result={'name':name,'source_count':len(sources),'w_degree4_monomials':len(mons),'unit_pivot_rank':len(piv),'residual_image_rank':r,'seconds':time.monotonic()-start,'all_original_denominators_known_units':True,'source_parameter_unit_content_removed':True,'explicit_extra_parameter_units':[str(params[j]) for j in sorted(allowed)]}
if r<=4:
 zero=(0,)*r
 def mul(A,B):
  out={}
  for ma,ca in A.items():
   for mb,cb in B.items():
    m=tuple(a+b for a,b in zip(ma,mb));out[m]=out.get(m,G.zero)+ca*cb
  return {m:c for m,c in out.items() if c}
 powers={}
 for j in range(9):
  lin={tuple(int(k==i) for k in range(r)):echelon[i][j] for i in range(r) if echelon[i][j]};powers[j,0]={zero:G.one};powers[j,1]=lin;powers[j,2]=mul(lin,lin);powers[j,3]=mul(powers[j,2],lin)
 image={}
 for mon,co in psrow.items():
  pp={zero:co}
  for j,e in enumerate(mon):
   if e:pp=mul(pp,powers[j,e])
  for m,c in pp.items():image[m]=image.get(m,G.zero)+c
 image={m:c for m,c in image.items() if c};result['P_vanishes_identically_on_residual_image']=not image
 print(name,'P_IMAGE_ZERO',not image,'terms',len(image),'seconds',round(time.monotonic()-start,2),flush=True)
 if not image:result['conclusion']='Global P^4 ideal membership follows from unit-only row operations and P(residual)=0;all parameters in the original localization,not merely generic.'
open('work/1806_'+name+'_residue.json','w').write(json.dumps(result,indent=2)+'\n');print(name,'DONE',flush=True)
