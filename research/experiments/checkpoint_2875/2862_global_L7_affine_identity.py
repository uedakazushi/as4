from pathlib import Path
import json,sympy as s,time,sys,itertools
from flint import nmod_mat,fmpq
from sympy.polys.modulargcd import _integer_rational_reconstruction
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2861_adapted_zero_chart_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();P=nn['SS'];target=g[-1]*P*g[7]**2;sources=[(ix,p)for ix,p in nn['sources']if sum(j<6 for j in ix)>=5];prime=1000000007;points=[(2,3),(3,2),(1,1),(4,5)];mons=[]
for ix in itertools.combinations_with_replacement(range(11),5):
 m=[0]*11
 for j in ix:m[j]+=1
 mons.append(tuple(m))
col={m:j for j,m in enumerate(mons)};number=11*len(sources);unknowns=3*number;A=nmod_mat(len(mons)*len(points),unknowns+1,prime);inverse={}
def ev(poly,xx,ee):
 px=[pow(xx,j,prime)for j in range(30)];pe=[pow(ee,j,prime)for j in range(30)];out={}
 for m,c in poly.to_dict().items():
  den=int(c.denominator)
  if den not in inverse:inverse[den]=pow(den,-1,prime)
  co=int(c.numerator)*inverse[den]*px[m[-2]]*pe[m[-1]]%prime;k=m[:11];out[k]=(out.get(k,0)+co)%prime
 return {m:co for m,co in out.items()if co}
for point,(xx,ee)in enumerate(points):
 offset=point*len(mons)
 for j,(ix,poly)in enumerate(sources):
  for m,co in ev(poly,xx,ee).items():
   for k in range(11):
    mm=list(m);mm[k]+=1;row=offset+col[tuple(mm)];base=3*(11*j+k)
    for b,value in enumerate([1,xx,ee]):A[row,base+b]=co*value%prime
 for m,co in ev(target,xx,ee).items():A[offset+col[m],unknowns]=co
 print('AFFINE_COEFFICIENT_POINT_CONSTRAINT_READY',point,time.monotonic()-start,flush=True)
print('AFFINE_COEFFICIENT_RREF_START',A.nrows(),A.ncols(),time.monotonic()-start,flush=True);RR,rk=A.rref();piv=[];j=0
for i in range(rk):
 while not RR[i,j]:j+=1
 piv.append(j);j+=1
consistent=not piv or piv[-1]!=unknowns;print('AFFINE_COEFFICIENT_CONSISTENT',consistent,'rank',rk,time.monotonic()-start,flush=True);out={'status':'BOUNDED_FOUR_POINT_AFFINE_MULTIPLIER_SCREEN','prime':prime,'points':points,'source_subsets':'135Pf SSoverlap>=5 times11coordinates','shape':[A.nrows(),A.ncols()],'rank':rk,'consistent':consistent}
if consistent:
 coeffs=[0]*unknowns
 for i,j in enumerate(piv):coeffs[j]=int(RR[i,unknowns])
 rec=[_integer_rational_reconstruction(c,prime,s.ZZ)if c else s.QQ.zero for c in coeffs];ok=all(c is not None for c in rec);out['rational_reconstruction_succeeded']=ok
 if ok:
  answer=ctx.constant(0);witness=[]
  for j,co in enumerate(rec):
   if co:
    source_index,b=divmod(j,3);ix,pf=sources[source_index//11];k=source_index%11;factor=[ctx.constant(1),g[-2],g[-1]][b];co=fmpq(str(co));answer+=co*pf*g[k]*factor;witness.append([list(ix),k,b,str(co)])
  equal=answer==target;out.update({'status':'PASS_GLOBAL_MULTIVARIATE_QQ_L7_SQUARE_IDENTITY'if equal else'SAMPLE_AFFINE_SOLUTION_FAILS_GLOBAL_IDENTITY','global_polynomial_identity':equal,'witness':witness,'nonzero_coefficients':len(witness),'difference_terms':len(answer-target)});print('FULL_MULTIVARIATE_AFFINE_QQ_IDENTITY',equal,len(witness),len(answer-target),time.monotonic()-start,flush=True)
 else:out['failed_reconstruction_count']=sum(c is None for c in rec)
out['seconds']=time.monotonic()-start;Path('work/2862_global_L7_affine_identity.json').write_text(json.dumps(out,indent=2)+'\n')
