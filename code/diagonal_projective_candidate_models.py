"""Generic diagonal original algebras in projective V4=1 chart.
Independent child; source conics and auxiliary numerators are homogenized.
"""
import json,time,itertools,functools
import sympy as S
from exact_gaussian_number_field import Field,Wrapped,tt,ii
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from flint import fmpq

def construct(root,branch,full_nil=False):
 st=time.monotonic();family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());hs,ss,ff,xs,ys,ts,nv=S.symbols('hh v4 v5 x y t nn');loc={'hh':hs,'v4':ss,'v5':ff,'x':xs,'y':ys,'t':ts}
 assert branch in ['h1','quadratic'] and not full_nil
 from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
 B=GaussianMultivariateFunctionField(hs if branch=='quadratic' else nv);K=None
 if branch=='quadratic':h0=B(hs);n0=h0+1+1/h0;sub={ys:hs+1+1/hs,ts:0};parameter=hs;at=h0
 else:h0=B.one;n0=B(nv);sub={hs:1,ys:nv,ts:0};parameter=nv;at=n0
 read=lambda q:S.sympify(q.replace('^','**'),locals=loc)
 quadrics=[S.factor(read(q).subs(sub,simultaneous=True)) for q in family['quadrics']];q2=S.Poly(quadrics[1],ff);assert q2.degree()==2 and not q2.nth(1);f_square=S.cancel(-q2.nth(0)/q2.nth(2));s_quadratic=S.Poly(S.cancel(quadrics[0].subs(ff**2,f_square)),ss);assert s_quadratic.degree()==2
 def evaluate(expr,values,F):
  expr=S.cancel(expr if not isinstance(expr,str) else read(expr));num,den=expr.as_numer_denom();variables=list(values)
  def ev(p):
   out=F.zero
   for ex,c in S.Poly(p,*variables,domain=S.QQ).terms():
    v=F(S.Rational(c))
    for a,e in zip(variables,ex):v*=values[a]**e
    out+=v
   return out
  return ev(num)/ev(den)
 A,b,c=[evaluate(s_quadratic.nth(k),{parameter:at},B) for k in [2,1,0]];assert full_norm(c)
 D=b*b-4*A*c;assert full_norm(D)
 # Normalize the rational discriminant by extracting all square factors.
 exprD=S.factor(s_quadratic.nth(1)**2-4*s_quadratic.nth(2)*s_quadratic.nth(0));numD,denD=exprD.as_numer_denom();cn,fn=S.factor_list(numD,parameter);cd,fd=S.factor_list(denD,parameter);scale_expr=S.Integer(1);small_expr=cn/cd
 for factor,exponent in fn+[(f,-e) for f,e in fd]:
  q,r=divmod(exponent,2);scale_expr*=factor**q;small_expr*=factor**r
 lam=evaluate(scale_expr,{parameter:at},B);Dsmall=evaluate(small_expr,{parameter:at},B);assert D==lam*lam*Dsmall
 H=IteratedQuadraticAlgebra(B,Dsmall);zH=(-H(b)+H(lam)*H.generator)/(2*H(c));assert not(H(c)*zH*zH+H(b)*zH+H(A))
 zz=S.Symbol('zz')
 def homogeneous(expr,degree):
  pol=S.Poly(S.cancel(expr),ss,ff);assert all(sum(ex)<=degree for ex,co in pol.terms());return S.expand(sum(co*ss**ex[0]*ff**ex[1]*zz**(degree-sum(ex)) for ex,co in pol.terms()))
 f2=evaluate(homogeneous(f_square,2),{parameter:H(at),ss:H.one,zz:zH},H);assert full_norm(f2)
 F=IteratedQuadraticAlgebra(H,f2);h,n,s,f=F(H(h0)),F(H(n0)),F.one,F.generator
 z,o=F.zero,F.one;zcoord=F(zH);values={hs:h,ss:s,ff:f,xs:n,ys:n,ts:z,zz:zcoord};assert all(not evaluate(homogeneous(read(q),2),values,F) for q in family['quadrics']);denexpr=read(family['auxiliary_denominator']);assert not denexpr.has(ss,ff);den=evaluate(denexpr,values,F);assert full_norm(den);u,g,j=[evaluate(homogeneous(read(q),1),values,F)/den for q in family['auxiliary_numerators']];V=[z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*((n-2*h)*s+u);V[3]=(n-2*h)*s-2*u;V[6]=-u;V[8]=h*u;V[11]=zcoord

 for k,row in zip(family['linear_solved_coordinates'],family['linear_rows']):
  co=[evaluate(read(q),{xs:n,ys:n,ts:z},F) for q in row];V[k]=-sum((co[j]*V[j] for j in range(12) if j!=k),z)/co[k]
 C=[[z]*12 for _ in range(12)]
 for row,(i,j) in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  C[i][j]=sum((evaluate(read(co),{xs:n,ys:n,ts:z},F)*V[k] for k,co in enumerate(row) if co!='0'),z);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return o
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),z)
 P=pf(tuple(range(6)));assert full_norm(P);assert all(not pf(tuple(range(6))+tail) for tail in itertools.combinations(range(6,12),2));assert full_norm(s);assert (n*V[4]+2*V[6]-V[3])/(2*V[4])==h
 for row in family['linear_rows']:assert not sum((evaluate(read(co),{xs:n,ys:n,ts:z},F)*v for co,v in zip(row,V)),z)
 LL=[[z]*12 for _ in range(16)]
 for col,terms in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,n),(2,n/2),(8,n/2)]]):
  for row,co in terms:LL[row][col]=co
 im=F(B(S.I))
 for col,(i,j) in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=im;LL[4*j+i][col]=-im
 FC=[[sum((LL[i][j]*C[j][k] for j in range(12)),z) for k in range(12)] for i in range(16)];R=[row[:6] for row in FC];w=[sum((FC[i][k]*LL[j][k] for k in range(12)),z) for i in range(16) for j in range(16)];assert all(w[64*b+16*c+4*d+a]==im*w[64*a+16*b+4*c+d] for a,b,c,d in itertools.product(range(4),repeat=4))
 generator_signs=[1,-1,1,-1]
 assert all(generator_signs[a]*generator_signs[b]*generator_signs[c]*generator_signs[d]*w[64*a+16*b+4*c+d]==-w[64*a+16*b+4*c+d].conjugate() for a,b,c,d in itertools.product(range(4),repeat=4))
 # Explicit fixed-point obstructions for the full diagonal Klein group.
 assert full_norm(f)
 if branch=='quadratic':assert full_norm(h-1/h) and full_norm(h-1)
 else:assert full_norm(2*zcoord-4*(n-2))
 # Recheck the original reflection and h -> h^-1 in the actual coefficient algebra.
 reflection=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json').read_text());JV=[sum((evaluate(read(co),{xs:n,ys:n,ts:z},F)*V[j] for j,co in enumerate(row) if co!='0'),z) for row in reflection['reflection_T']];assert full_norm(JV[4]);assert (n*JV[4]+2*JV[6]-JV[3])/(2*JV[4])==1/h
 if branch=='h1':assert JV[4]==s and JV[11]==4*(n-2)*s-zcoord and JV[5]==-f
 return {'branch':branch,'full_nil':full_nil,'K':K,'B':B,'H':H,'F':F,'n':n,'h':h,'s':s,'f':f,'V':V,'C':C,'R':R,'tensor':w,'P':P,'s_discriminant':D,'f_square':f2,'normalization_scale':F(H(lam)),'conic_coefficients_B':[A,b,c],'discriminant_scale_B':lam,'construction_seconds':time.monotonic()-st}
