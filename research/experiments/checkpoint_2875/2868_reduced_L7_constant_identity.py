from pathlib import Path
import json,sympy as s,time,sys,itertools
from flint import nmod_mat,fmpq
from sympy.polys.modulargcd import _integer_rational_reconstruction
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();mode=sys.argv[1]if len(sys.argv)>1 else'original';xi,eta=s.symbols('xi eta',real=True);data=json.loads(Path('work/2865_reduced_L7_kernel.json'if mode=='reduced'else'work/2840_canonical_full_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row[:11]]for row in data['canonical_kernel']]);h=s.symbols('h0:11')
if mode=='adapted':
 p,q,z=h[8:];vv=s.Matrix([xi*(z-p)+h[0],p+2*q-2*z+h[1],p+q-z+h[2],-p-q+z+h[3],(p+h[4])/2,(xi-1)*(p+q)+z+h[5],p+q+(xi-1)*z+h[6],p+2*q+h[7],p,q,z]);T=vv.jacobian(h);assert s.factor(T.det())==s.Rational(1,2);N=N*T
nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();P=nn['SS'];L=g[7]if mode in ['adapted','reduced']else g[7]-g[8]-2*g[9];power=int(sys.argv[2])if len(sys.argv)>2 else 1;target=g[-1]**power*P*L*L;sources=[(ix,p)for ix,p in nn['sources']if sum(j<6 for j in ix)>=5];prime=1000000007;points=[(2,3),(3,2)];mons=[]
for ix in itertools.combinations_with_replacement(range(11),5):
 m=[0]*11
 for j in ix:m[j]+=1
 mons.append(tuple(m))
col={m:j for j,m in enumerate(mons)};inverse={}
def ev(poly,xx,ee):
 px=[pow(xx,j,prime)for j in range(30)];pe=[pow(ee,j,prime)for j in range(30)];out={}
 for m,c in poly.to_dict().items():
  d=int(c.denominator)
  if d not in inverse:inverse[d]=pow(d,-1,prime)
  co=int(c.numerator)*inverse[d]*px[m[-2]]*pe[m[-1]]%prime;k=m[:11];out[k]=(out.get(k,0)+co)%prime
 return {m:co for m,co in out.items()if co}
rows=[[0]*(len(mons)*len(points))for _ in range(11*len(sources))];rhs=[0]*(len(mons)*len(points))
for point,(xx,ee)in enumerate(points):
 offset=point*len(mons)
 for j,(ix,poly)in enumerate(sources):
  for m,co in ev(poly,xx,ee).items():
   for k in range(11):mm=list(m);mm[k]+=1;rows[11*j+k][offset+col[tuple(mm)]]=co
 for m,co in ev(target,xx,ee).items():rhs[offset+col[m]]=co
print('TWO_POINT_CONSTANT_SOURCE_CONSTRAINTS_READY',mode,len(rows),len(rhs),time.monotonic()-start,flush=True);M=nmod_mat(rows,prime);rank=M.rank();aug=nmod_mat(rows+[rhs],prime).rank();print('CONSTANT_COEFFICIENT_ANSATZ_RANK',mode,rank,aug,rank==aug,time.monotonic()-start,flush=True);out={'status':'BOUNDED_TWO_POINT_CONSTANT_MULTIPLIER_SCREEN','mode':mode,'eta_power':power,'source_rank':rank,'augmented_rank':aug,'sources':len(rows),'point_constraints':points,'prime':prime}
if rank==aug:
 A=M.transpose().augment(nmod_mat([[c]for c in rhs],prime));RR,rk=A.rref();assert rk==rank;coeffs=[0]*len(rows);jj=0
 for i in range(rk):
  while not RR[i,jj]:jj+=1
  assert jj<len(rows);coeffs[jj]=int(RR[i,len(rows)]);jj+=1
 reconstructed=[_integer_rational_reconstruction(c,prime,s.ZZ)if c else s.QQ.zero for c in coeffs];ok=all(c is not None for c in reconstructed);out['rational_reconstruction_succeeded']=ok
 if ok:
  answer=ctx.constant(0);witness=[]
  for j,co in enumerate(reconstructed):
   if co:
    ix,pf=sources[j//11];k=j%11;co=fmpq(str(co));answer+=co*pf*g[k];witness.append([list(ix),k,str(co)])
  equal=answer==target;out.update({'status':'PASS_GLOBAL_MULTIVARIATE_QQ_L7_SQUARE_IDENTITY'if equal else'SAMPLE_SOLUTION_FAILS_GLOBAL_IDENTITY','global_polynomial_identity':equal,'witness':witness,'nonzero_coefficients':len(witness),'difference_terms':len(answer-target)});print('FULL_MULTIVARIATE_QQ_IDENTITY',mode,equal,len(witness),len(answer-target),time.monotonic()-start,flush=True)
out['seconds']=time.monotonic()-start;Path('work/2860_global_L7_constant_identity_'+mode+'_eta'+str(power)+'.json').write_text(json.dumps(out,indent=2)+'\n')
