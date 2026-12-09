from pathlib import Path
import json,runpy,itertools,time,sympy as S,inspect
ns=runpy.run_path('work/4629_candidate_finite_filtration.py',run_name='setup');globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
from exact_gaussian_multivariate_function import NativeQuadraticFraction
class TowerQuadraticField(NativeQuadraticFunctionField):
 def __call__(self,value):
  if isinstance(value,NativeQuadraticFraction) and value.F is not self:
   return NativeQuadraticFraction(self,self.base(value),self.base.zero)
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
sp=S.Poly(S.sympify(model['s_quadratic'],locals=loc),ss);A=eval_expr(sp.nth(2),{hs:h0},B);b=eval_expr(sp.nth(1),{hs:h0},B);c=eval_expr(sp.nth(0),{hs:h0},B);D=b*b-4*A*c;assert not D;H=NativeQuadraticFunctionField(B,0);sH=(-H(b)+H.generator)/(2*H(A));assert H.generator and H.generator*H.generator==H.zero;assert not(H(A)*sH*sH+H(b)*sH+H(c));f2=eval_expr(model['f_square'],{hs:H(h0),ss:sH},H);assert f2 and f2.norm() and f2.norm().norm()
F=NativeQuadraticFunctionField(H,f2);h,n,s,f=F(H(h0)),F(H(n0)),F(sH),F.generator;z,o=F.zero,F.one;values={hs:h,ss:s,ff:f,xs:n,ys:n,ts:z};assert all(not eval_expr(q,values,F) for q in family['quadrics']);den=eval_expr(family['auxiliary_denominator'],values,F);u,g,j=[eval_expr(q,values,F)/den for q in family['auxiliary_numerators']];V=[z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*((n-2*h)*s+u);V[3]=(n-2*h)*s-2*u;V[6]=-u;V[8]=h*u;V[11]=o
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

assert P.norm().norm().norm() and s.norm().norm().norm();assert (n*V[4]+2*V[6]-V[3])/(2*V[4])==h
for row in family['linear_rows']:assert not sum((eval_expr(c,{xs:n,ys:n,ts:z},F)*v for c,v in zip(row,V)),z)
def encode(a):
 if isinstance(a,Elt):return list(map(str,K.vec(a.p)))
 return [encode(a.a),encode(a.b)]
r={'status':'EXACT_FULL_NILPOTENT_QUADRATIC_H_MODEL_PUNIT_AND_ORIGINAL_RELATIONS','scope':'2n²+n−5=0, h²+(1−n)h+1=0, full repeated-s conic model including nonzero squarezero epsilon; free length8 per closed n. Not alone whole fiber exhaustion.','base_h_polynomial':['1','5/2','1','5/2','1'],'s_discriminant_zero':True,'s_nilpotent_generator_nonzero_square_zero':True,'s_unit':True,'f_square_unit':True,'f_square':encode(F.square),'principal_Pf_unit_in_full_nilpotent_algebra':True,'all15_original_border_Pf_zero_in_full_nilpotent_algebra':True,'all256_twisted_cyclic_coefficients':True,'all_three_original_linear_conditions_zero':True,'h_recovered_from_original_V_by_unit_s':True,'original_coordinates':[encode(v) for v in V],'seconds':time.monotonic()-st};Path('work/4655_quadratic_collision_full_nil_model.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
