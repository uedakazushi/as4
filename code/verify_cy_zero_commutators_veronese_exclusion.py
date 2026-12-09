"""Exclude the entire zero-commutator CY Veronese projection.

All maximal isotropic planes and all integrable cubics are covered. The
remaining two affine candidate charts are entire translation orbits; their
representatives fail the required Hilbert dimensions in degrees3 and4.
"""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
import json,time
import sympy as s
from verify_scalar_large_commutators import K,product_basis,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from exact_multivariate_hilbert import hilbert

def monomials(v,n):return [s.prod(v[i] for i in t) for t in combinations_with_replacement(range(len(v)),n)]
def coeff(f,mons,v):return s.Matrix([s.Poly(s.expand(f),*v).coeff_monomial(m) for m in mons])
def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();a,b,c,d=Y;W=[a,b,c];qs=[a*a,b*b,c*c,a*b,a*c,b*c]
 U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*K);A=s.zeros(6)
 for i,j in [(0,1),(0,2),(1,2)]:A[i,j]=A[j,i]=s.Rational(1,2)
 for i in [3,4,5]:A[i,i]=-1
 assert A.det()==-s.Rational(1,4)
 # All six Veronese quadratic relations; coefficient ranks1/2/3 give
 # relation matrix ranks3/4/6, respectively.
 zz=s.symbols('z:6');Z=s.Matrix([[zz[0],zz[3],zz[4]],[zz[3],zz[1],zz[5]],[zz[4],zz[5],zz[2]]]);adj=Z.adjugate()
 for n,rank in [(1,3),(2,4),(3,6)]:assert (s.hessian(sum(adj[i,i] for i in range(n)),zz)/2).rank()==rank
 products=s.Matrix.hstack(*[coeff(qs[i]*qs[j],monomials(W,4),W) for i,j in combinations_with_replacement(range(6),2)]);assert products.rank()==15
 Cb=product_basis();Cm=s.Matrix.hstack(*[cyclic(Cb[:,j],1) for j in range(21)]);SS=U*A*U.T
 sol,free=Cm.gauss_jordan_solve(-cyclic(s.Matrix(list(SS)),1));sol=sol.subs(dict.fromkeys(free,0));C=s.zeros(6)
 for vv,(i,j) in zip(sol,combinations_with_replacement(range(6),2)):C[i,j]=C[j,i]=vv
 J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1;C-=C[0,5]*J
 assert C==s.diag(s.Rational(1,4),s.Rational(1,4),0,s.Rational(1,4),0,0)
 mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(6) for kk in K]);lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(36)]);ker=s.Matrix.hstack(*lin.nullspace());assert ker.cols==25
 x=s.symbols('x:25');g=s.symbols('g');B=s.Matrix(6,6,ker*s.Matrix(x));D=(C+g*J-B.T*A.inv()*B).applyfunc(s.expand);E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
 internal=[0,1,3];external=[2,4,5];cubic_variables=sorted(set().union(*[e.free_symbols for e in B[:,external]]),key=str);assert len(cubic_variables)==10
 cubics=monomials(W,3);z=s.symbols('p:10');Pgeneral=sum(v*m for v,m in zip(z,cubics));grad=s.Matrix([[s.Poly(s.diff(Pgeneral,v)/3,*W).coeff_monomial(q) for v in W] for q in qs])
 cubic_map=s.solve(list(B[:,external]-grad),cubic_variables,dict=True);assert len(cubic_map)==1
 # An explicit equivariant isometry Lambda^2(Sym^3 k^2) -> Sym^2 W.
 u=a+s.I*b;v=c;w=-a+s.I*b;phi=[u*u,2*u*v,-u*w+4*v*v,u*w,2*v*w,w*w];Phi=s.Matrix.hstack(*[coeff(q,qs,W) for q in phi]);assert (Phi.T*A.inv()*Phi+8*J).applyfunc(s.expand)==s.zeros(6)
 pairs=list(combinations(range(4),2))
 def wedge(v,w):return s.Matrix([v[i]*w[j]-v[j]*w[i] for i,j in pairs])
 for deriv,M in [([-c,-s.I*c,a+s.I*b],s.Matrix([[0,1,0,0],[0,0,2,0],[0,0,0,3],[0,0,0,0]])),
   ([c,-s.I*c,-a+s.I*b],s.Matrix([[0,0,0,0],[3,0,0,0],[0,2,0,0],[0,0,1,0]]))]:
  Wedge=s.Matrix.hstack(*[wedge(M[:,i],s.eye(4)[:,j])+wedge(s.eye(4)[:,i],M[:,j]) for i,j in pairs])
  on_quad=s.Matrix.hstack(*[coeff(sum(s.diff(q,W[j])*deriv[j] for j in range(3)),qs,W) for q in qs]);assert (on_quad*Phi-Phi*Wedge).applyfunc(s.expand)==s.zeros(6)
 J4=s.zeros(4);J4[0,3]=1;J4[3,0]=-1;J4[1,2]=-s.Rational(1,3);J4[2,1]=s.Rational(1,3)
 plane_reports=[];planes={};integrable={}
 for typ in ['alpha','beta']:
  for name,ss in [('triple',s.eye(4)[:,0]),('double',s.eye(4)[:,1]),('distinct',s.Matrix([0,1,-1,0]))]:
   if typ=='alpha':G=s.Matrix.hstack(*[wedge(ss,s.eye(4)[:,i]) for i in range(4)]);G=s.Matrix.hstack(*G.columnspace())
   else:HH=(ss.T*J4).nullspace();G=s.Matrix.hstack(*[wedge(HH[i],HH[j]) for i,j in combinations(range(3),2)])
   LL=(Phi*G).applyfunc(s.expand);assert (LL.T*A.inv()*LL).applyfunc(s.expand)==s.zeros(3)
   perp=s.Matrix.hstack(*LL.T.nullspace());eq=list(perp.T*grad);mat,rhs=s.linear_eq_to_matrix(eq,z);null=mat.nullspace();ps=[s.expand(sum(v*m for v,m in zip(col,cubics))) for col in null]
   planes[(typ,name)]=LL;integrable[(typ,name)]=ps;plane_reports.append({'type':typ,'root_type':name,'plane':str(LL),'cubic_kernel':list(map(str,ps)),'dimension':len(ps)})
 target_spaces={('alpha','triple'):[u**3,u*u*v,u*(-u*w+8*v*v)],('alpha','double'):[u**3,u*u*w],('beta','triple'):[u**3,u*u*v,u*u*w],('beta','double'):[u**3]}
 for key,ps in target_spaces.items():
  expected=s.Matrix.hstack(*[coeff(q,cubics,W) for q in ps]);actual=s.Matrix.hstack(*[coeff(q,cubics,W) for q in integrable[key]])
  assert expected.rank()==actual.rank()==expected.row_join(actual).rank()
 assert len(integrable[('alpha','distinct')])==len(integrable[('beta','distinct')])==1
 # Unipotent normalization in the two three-dimensional cubic spaces.
 uu,vv,ww,t,lam=s.symbols('u v w t lam');AA,BB,CC=s.symbols('AA BB CC');sub={vv:vv+t*uu,ww:ww+2*t*vv+t*t*uu}
 pol=uu*uu*(AA*uu+BB*vv+CC*ww)
 assert s.expand(pol.subs(sub,simultaneous=True)-uu*uu*((AA+BB*t+CC*t*t)*uu+(BB+2*CC*t)*vv+CC*ww))==0
 pol=AA*uu**3+BB*uu*uu*vv+CC*uu*(-uu*ww+8*vv*vv)
 assert s.expand(pol.subs(sub,simultaneous=True)-((AA+BB*t+7*CC*t*t)*uu**3+(BB+14*CC*t)*uu*uu*vv+CC*uu*(-uu*ww+8*vv*vv)))==0
 # P0: Dcross forces gamma0 and all relations lie in W^2. The free
 # product grading gives dim A3=25+dim (T(W)/(R))3 >=25.
 vals0=dict.fromkeys(cubic_variables,0);assert D.subs(vals0)[0,5]==g
 Rzero=(U+Km*B.T*A.inv()).subs({**vals0,g:0});assert all(Rzero[i,j]==0 for i in [3,7,11,12,13,14,15] for j in range(6))
 ell=u;mm=-w
 models=[('cube',ell**3),('tangent',ell**2*c),('transverse',ell**2*mm),('transverse_cube',ell**2*(mm+ell)),
  ('mixed',ell*(ell*mm+8*c*c)),('mixed_cube',ell*(ell*mm+8*c*c)+ell**3),
  ('alpha_distinct',integrable[('alpha','distinct')][0]),('beta_distinct',integrable[('beta','distinct')][0])]
 audits=[];ts=s.symbols('tau0:12');ids=list(E.T.rref()[1]);left=E[ids,:].inv();kid=list(ker.T.rref()[1]);kleft=ker[kid,:].inv()
 for name,P in models:
  target=s.Matrix([[s.Poly(s.diff(P,t)/3,*W).coeff_monomial(q) for t in W] for q in qs]);values=s.solve(list(B[:,external]-target),cubic_variables,dict=True)[0]
  QQ=D.subs(values).applyfunc(s.expand);assert QQ[external,external]==s.zeros(3)
  remaining=[v for v in x if v not in values]+[g];L,rhs=s.linear_eq_to_matrix(list(QQ[internal,external]),remaining);sol,free=L.gauss_jordan_solve(rhs);linear=dict(zip(remaining,sol));res=QQ.subs(linear,simultaneous=True).applyfunc(s.expand)
  audit={'name':name,'cubic':str(P),'cubic_coefficients':{str(a):str(b) for a,b in values.items()},'linear_substitution':{str(a):str(b) for a,b in linear.items()},'residual_equations':list(map(str,sorted(set(res),key=str)))}
  if name in ['cube','tangent','transverse','transverse_cube']:
   assert linear[g]==0;R=(U+Km*B.T*A.inv()).subs(values).subs(linear,simultaneous=True).applyfunc(s.expand)
   vc=coeff(ell*ell,qs,W);assert (R*vc-tensor_quad(ell*ell)).applyfunc(s.expand)==s.zeros(16,1)
   audit['conclusion']='actual (a+i*b)^2 relation';audits.append(audit);continue
  variables=sorted(set().union(*[e.free_symbols for e in res]),key=str);GB=s.groebner(list(res),*variables,order='grevlex',domain=s.QQ_I);audit['basis']=list(map(str,GB))
  if name in ['mixed','mixed_cube']:
   assert list(GB)==[1];audit['conclusion']='no candidate';audits.append(audit);continue
  alpha=name=='alpha_distinct';gv=s.I/3 if alpha else 3*s.sqrt(3)/4;ff=[ts[1],ts[3],ts[5]] if alpha else [ts[1],ts[4],ts[5]]
  targets=([9*ts[6]**2+1,2*ts[0]+3*s.I*ts[3]-6*ts[6],ts[2]-ts[5],2*ts[4]-3*ts[6]] if alpha else
    [16*ts[6]**2-27,8*ts[0]+7*s.I*ts[1]+9*s.I*ts[5],9*ts[2]-2*ts[6],72*ts[3]+63*s.I*ts[4]+14*s.I*ts[6]])
  assert all(GB.reduce(f)[1]==0 for f in targets)
  def params(freevalues):
   sub={ts[6]:gv,**dict(zip(ff,freevalues))}
   if alpha:sub.update({ts[0]:3*gv-3*s.I*sub[ts[3]]/2,ts[2]:sub[ts[5]],ts[4]:3*gv/2})
   else:sub.update({ts[0]:-7*s.I*sub[ts[1]]/8-9*s.I*sub[ts[5]]/8,ts[2]:2*gv/9,ts[3]:-7*s.I*sub[ts[4]]/8-7*s.I*gv/36})
   return {**values,**{a:s.simplify(b.subs(sub,simultaneous=True)) for a,b in linear.items()}}
  normal=params([0,0,0]);assert D.subs(normal).applyfunc(s.simplify)==s.zeros(6)
  # Every free parameter is obtained by a d-translation, with constant
  # nonzero determinant; full coefficient-matrix equality is checked.
  zt=s.symbols('z0:3');N=s.eye(4)
  for j in range(3):N[j,3]=zt[j]
  tensor=s.kronecker_product(N,N);im=(left*(tensor*F.subs(normal)*tensor.T)[ids,ids]*left.T).applyfunc(s.expand)
  bb=s.Matrix(list(im[:6,6:]));coords=(kleft*bb[kid,:]).applyfunc(s.expand);links=[next(a for a,b in linear.items() if b==t) for t in ff];images=[coords[x.index(v)] for v in links];jac=s.Matrix(images).jacobian(zt)
  assert s.factor(jac.det())==(s.Rational(8,27) if alpha else -72)
  expected=A.row_join(B).col_join(B.T.row_join(C+g*J)).subs(params(images)).applyfunc(s.simplify);assert (im-expected).applyfunc(s.simplify)==s.zeros(12)
  # diag(1,-1,-1,-1) preserves the cubic normalization and flips gamma.
  assert s.expand(P.subs({b:-b,c:-c},simultaneous=True)+P)==0
  flip=s.diag(1,-1,-1,-1);ft=s.kronecker_product(flip,flip);imflip=(left*(ft*F.subs(normal)*ft.T)[ids,ids]*left.T).applyfunc(s.simplify)
  assert imflip[:6,6:][:,external]==B[:,external].subs(normal)
  assert (imflip[6:,6:]-C+gv*J).applyfunc(s.simplify)==s.zeros(6)
  R=(U+Km*B.T*A.inv()).subs(normal).applyfunc(s.simplify);field=s.QQ_I if alpha else s.QQ.algebraic_field(s.I,s.sqrt(3));degree=3 if alpha else 4
  rels=[[(i//4,i%4,field.from_sympy(R[i,j])) for i in range(16) if R[i,j]] for j in range(6)];dims,steps=hilbert(rels,field,degree)
  assert dims==([1,4,10,22] if alpha else [1,4,10,20,37])
  audit.update(normal={str(a):str(b) for a,b in normal.items()},translation_parameters=list(map(str,ff)),translation_images=list(map(str,images)),translation_jacobian=str(s.factor(jac.det())),signs='both signs are isomorphic via diag(1,-1,-1,-1)',dimensions=dims,steps=steps,conclusion='every candidate fails the required Hilbert function')
  audits.append(audit);print(name,'FULL CHART EXCLUSION PASS',flush=True)
 report={'status':'PASS','scope':'Complete exclusion of zero-commutator CY with U=Sym^2(W), dim W3.',
  'projection':list(map(str,qs)),'SS_matrix':str(A),'mixed_matrix':str(B),'mixed_dimension':25,'KK_fixed':str(C),
  'isotropic_plane_isometry':str(Phi),'plane_and_cubic_audits':plane_reports,'zero_cubic_obstruction':'gamma0 and R subset W^2 imply A3>=25',
  'candidate_audits':audits,'elapsed_seconds':time.monotonic()-start,
  'limitations':['Other six-dimensional symmetric projections and other global strata remain open.','Independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_zero_commutators_veronese_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete Veronese projection exclusion; all maximal isotropic planes and eight cubic positions covered',flush=True)
if __name__=='__main__':main()
