from pathlib import Path
import json,runpy,itertools,time,sympy as S,inspect
ns=runpy.run_path('work/4629_candidate_finite_filtration.py',run_name='setup');globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
from exact_gaussian_multivariate_function import NativeQuadraticFraction
class TowerQuadraticField(NativeQuadraticFunctionField):
 def __call__(self,value):
  if isinstance(value,NativeQuadraticFraction) and value.F is self.base:
   return NativeQuadraticFraction(self,value,self.base.zero)
  return super().__call__(value)
NativeQuadraticFunctionField=TowerQuadraticField
st=time.monotonic();family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));K=Field([['1','0'],['5/2','0'],['1','0'],['5/2','0'],['1','0']]);B=Wrapped(K);h0=B(tt);n0=h0+1+1/h0
assert not (2*n0*n0+n0-5)
hs,ss,ff=S.symbols('hh v4 v5');xs,ys,ts=S.symbols('x y t');loc={'hh':hs,'v4':ss,'v5':ff,'x':xs,'y':ys,'t':ts,'nn':S.Symbol('nn')};models=json.load(open('work/4647_diagonal_small_model_critical_factors.json'));model=models[1]
def eval_expr(expr,values,F):
 expr=S.cancel(S.sympify(expr,locals=loc));num,den=expr.as_numer_denom();variables=list(values)
 def ev(p):
  out=F.zero
  for ex,c in S.Poly(p,*variables,domain=S.QQ).terms():
   v=F(fmpq(str(c)))
   for a,e in zip(variables,ex):v*=values[a]**e
   out+=v
  return out
 return ev(num)/ev(den)
sp=S.Poly(S.sympify(model['s_quadratic'],locals=loc),ss);A=eval_expr(sp.nth(2),{hs:h0},B);b=eval_expr(sp.nth(1),{hs:h0},B);c=eval_expr(sp.nth(0),{hs:h0},B);s0=-b/(2*A);assert not(A*s0*s0+b*s0+c);f2=eval_expr(model['f_square'],{hs:h0,ss:s0},B);assert f2
F=NativeQuadraticFunctionField(B,f2);h,n,s,f=F(h0),F(n0),F(s0),F.generator;z,o=F.zero,F.one;values={hs:h,ss:s,ff:f,xs:n,ys:n,ts:z};assert all(not eval_expr(q,values,F) for q in family['quadrics']);den=eval_expr(family['auxiliary_denominator'],values,F);u,g,j=[eval_expr(q,values,F)/den for q in family['auxiliary_numerators']];V=[z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*((n-2*h)*s+u);V[3]=(n-2*h)*s-2*u;V[6]=-u;V[8]=h*u;V[11]=o
for k,row in zip(family['linear_solved_coordinates'],family['linear_rows']):
 co=[eval_expr(q,{xs:n,ys:n,ts:z},F) for q in row];V[k]=-sum((co[j]*V[j] for j in range(12) if j!=k),z)/co[k]
C=[[z]*12 for _ in range(12)]
for row,(i,j) in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=sum((eval_expr(c,{xs:n,ys:n,ts:z},F)*V[k] for k,c in enumerate(row) if c!='0'),z);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return o
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),z)
P=pf(tuple(range(6)));assert P and P.norm();assert all(not pf(tuple(range(6))+tail) for tail in itertools.combinations(range(6,12),2));print('CRITICAL_QUADRATIC_ALL_ORIGINAL_BORDER_PF_PUNIT_PASS',time.monotonic()-st,flush=True)
LL=[[z]*12 for _ in range(16)]
for col,terms in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,n),(2,n/2),(8,n/2)]]):
 for row,c in terms:LL[row][col]=c
im=F(B(ii))
for col,(i,j) in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=im;LL[4*j+i][col]=-im
FC=[[sum((LL[i][j]*C[j][k] for j in range(12)),z) for k in range(12)] for i in range(16)];R=[row[:6] for row in FC];w=[sum((FC[i][k]*LL[j][k] for k in range(12)),z) for i in range(16) for j in range(16)];assert all(w[64*b+16*c+4*d+a]==im*w[64*a+16*b+4*c+d] for a,b,c,d in itertools.product(range(4),repeat=4))
# Permit confluent point quadratics, using the base field directly when their discriminant is zero.
func=inspect.getsource(point_quadratic);func=func.replace('Q=NativeQuadraticFunctionField(F,b*b-4*c);assert Q.square\n q=(-Q(b)+Q.generator)/2', 'D=b*b-4*c;Q=NativeQuadraticFunctionField(F,D) if D else F\n q=(-Q(b)+Q.generator)/2 if D else -b/2');exec(compile(func,'confluent_point_quadratic','exec'))
errors=[]
for chart in [0,3]:
 try:Q,psi,up,um=point_quadratic(F,R,chart);break
 except (AssertionError,StopIteration,ZeroDivisionError) as ex:errors.append([chart,type(ex).__name__,str(ex)])
else:raise AssertionError(('NO_POINT_QUADRATIC',errors))
# Embeddings choose minors only; all later identities remain over exact number fields.
T=S.Symbol('T');found=False
for prime in S.primerange(1000000000,1000050000):
 prime=int(prime)
 if prime%4!=1:continue
 imod=int(S.sqrt_mod(-1,prime,all_roots=True)[0]);coeff={}
 try:
  for (a,b),co in K.h.to_dict().items():coeff[a]=(coeff.get(a,0)+int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(imod,b,prime))%prime
  roots=S.Poly(sum(co*T**a for a,co in coeff.items()),T,modulus=prime).ground_roots()
  for at in roots:
   at=int(at)%prime
   def sb(a):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(at,ex[0],prime)*pow(imod,ex[1],prime) for ex,co in B(a).p.to_dict().items())%prime
   for fm0 in S.sqrt_mod(sb(F.square),prime,all_roots=True):
    fm=int(fm0)
    def sf(a):return (sb(a.a)+fm*sb(a.b))%prime
    qroots=[0] if Q is F else S.sqrt_mod(sf(Q.square),prime,all_roots=True)
    if qroots:qm=int(qroots[0]);found=True;break
   if found:break
  if found:break
 except (ZeroDivisionError,ValueError):continue
assert found
def sample(a):return sf(a) if Q is F else (sf(a.a)+qm*sf(a.b))%prime
RQ=[[Q(c) for c in row] for row in R]
def nextpoint(v):
 M=[[sum((RQ[4*i+j][k]*v[j] for j in range(4)),Q.zero) for i in range(4)] for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;p=ker[0];j=next(j for j in [chart,3-chart,1,2] if p[j]);return [c/p[j] for c in p]
points=[[Q(c) for c in up],[Q(c) for c in um]];first=[c/psi[chart] for c in psi];v=first
for k in range(4):points.append(v);v=nextpoint(v)
assert v==first;print('CRITICAL_QUADRATIC_POINT_CYCLE_PASS',chart,[prime,imod,at,fm,qm],time.monotonic()-st,flush=True)
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()};result=certify([Q(c) for c in w],Q,sample,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197 and all(norms)
def encodeB(a):return list(map(str,K.vec(a.p)))
def encodeF(a):return [encodeB(a.a),encodeB(a.b)]
def encodeQ(a):return encodeF(a) if Q is F else [encodeF(a.a),encodeF(a.b)]
report={'status':'EXACT_ALL_CONSTRUCTED_QUADRATIC_H_BRANCH_CANDIDATES_AT_2n2_PLUSn_MINUS5_ZERO_KOSZUL_AS','scope':'h quartic2h4+5h3+2h2+5h+2, n=h+1+1/h, all h2branches and both quadratic collision coefficients, f±. No exhaustive whole original fiber assertion yet.','base_h_polynomial':[[str(c) for c in row] for row in [['1','0'],['5/2','0'],['1','0'],['5/2','0'],['1','0']]],'f_square':encodeB(F.square),'auxiliary_square':None if Q is F else encodeF(Q.square),'points':[[encodeQ(c) for c in row] for row in points],'n':encodeB(n0),'s':encodeB(s0),'embedding':[prime,imod,at,fm,qm],'all15_original_border_Pf_zero':True,'principal_Pf_unit':True,'all256_original_twisted_cyclic_coefficients':True,'filtration':result,'unit_norms':197,'seconds':time.monotonic()-st};Path('work/4653_diagonal_quadratic_collision_candidates.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
