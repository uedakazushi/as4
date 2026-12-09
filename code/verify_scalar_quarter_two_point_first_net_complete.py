"""Complete nonzero balanced direction; closes every flag for first two-point net."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_first_net_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;r,t,k,h,v,w,x,y=s.symbols('r t k h v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));R=r*r-1;A=v-t;B=r*x-(r*r+1)*t;Kap=r*A*A+t*w*w;Delta=w*B-r*y*A

def model(rr,tt,vv,ww,xx,yy):return[a*(c-b),a*(d-rr*b),b*d+tt*a*a,c*d+vv*a*a+ww*a*b,b*c+d*d+xx*a*a+yy*a*b]
def shifted(rr,kk,hh,yy):return[a*(c-b),a*(d-rr*b),b*d+kk*a*a+hh*a*b,c*d+kk*a*a+(hh+1)*a*b,rr*(b*c+d*d)-(rr*rr+1)*b*d+yy*a*b]
def detpoly(B,pars):
 dom=s.QQ_I.poly_ring(*pars);M=DomainMatrix.from_Matrix(B.applyfunc(s.expand)).convert_to(dom).to_list();n=len(M);factor=dom.one
 while n:
  rn=[sum(bool(v)for v in row)for row in M];cn=[sum(bool(M[i][j])for i in range(n))for j in range(n)]
  choices=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(n)for j in range(n)if M[i][j] and M[i][j].is_ground]
  if not choices:break
  _,i,j=min(choices)
  if i:M[0],M[i]=M[i],M[0];factor=-factor
  if j:
   for row in M:row[0],row[j]=row[j],row[0]
   factor=-factor
  p=M[0][0];factor*=p;inv=dom.exquo(dom.one,p);top=M[0];M=[[M[i][j]-M[i][0]*inv*top[j]if M[i][0]and top[j]else M[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 value=dom.one if not n else DomainMatrix(M,(n,n),dom).det();return dom.to_sympy(factor*value)
def minor(M,rec,pars,expected,n):
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=detpoly(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)
models=[
 ('generic',model(r,t,v,w,x,y),[r,t,v,w,x,y],1,1),
 ('K0',[a*(c-b),a*(d-r*b),b*d+h*a*b,c*d+(h+1)*a*b,b*c+d*d+x*a*a+y*a*b],[r,h,x,y],2,r*r),
 ('D0',shifted(r,k,h,y),[r,k,h,y],3,(2*r*R)**3),
 ('w0A1',model(r,t,t+1,0,x,0),[r,t,x],3,(2*r*R)**3),
 ('wA0y1',model(r,t,t,0,x,1),[r,t,x],5,32),
 ('wAy0',[a*(c-b),a*(d-r*b),b*d+t*a*a,c*d+t*a*a,r*(b*c+d*d)+((r*r+1)*t+1)*a*a],[r,t],5,32),
 ('D0r1',shifted(1,k,h,y),[k,h,y],3,(2*(y-1))**3),
 ('D0r1y1',shifted(1,k,h,1),[k,h],3,1),
 ('w0A1r1',model(1,t,t+1,0,x,0),[t,x],3,(2*(x-2*t-1))**3),
 ('w0A1r1q0',model(1,t,t+1,0,2*t+1,0),[t],3,1)];assert len(proof['families'])==10
for rec,(name,U,pars,n,kdet) in zip(proof['families'],models):
 assert rec['name']==name and all(s.expand(s.sympify(q0)-q1)==0 for q0,q1 in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0
 def mm(which,expect):return minor(M,rec if which is None else rec['patches'][which],pars,expect,n)
 if name=='generic':mm(None,256*Kap*Delta**2)
 elif name=='K0':
  cc=(32-32*s.I)*r*r*x**3;m0=mm(None,cc*(h+1));m1=mm(0,cc*h);assert s.expand(m0-m1-cc)==0
 elif name=='D0':
  ell=h*r*r+y;cc=k**3*r**9*R
  m0=mm(0,-16*s.I*cc*(h+1)*(ell-1));m1=mm(1,(-16-16*s.I)*cc*(h+1)*ell);m2=mm(3,(16+16*s.I)*cc*h*(ell-1));m3=mm(4,-16*cc*h*ell)
  assert s.expand(m1/(-16-16*s.I)-m0/(-16*s.I)-m3/(-16)+m2/(16+16*s.I)-cc)==0
 elif name=='w0A1':
  ell=r*x-t;cc=r*r*R;m0=mm(None,-16*s.I*cc*(t+1)*(ell-1));m1=mm(0,-16*cc*t*ell);m2=mm(2,(16+16*s.I)*cc*t*(ell-1));m3=mm(3,(-16-16*s.I)*cc*(t+1)*ell)
  assert s.expand(m3/(-16-16*s.I)-m0/(-16*s.I)-m1/(-16)+m2/(16+16*s.I)-cc)==0
 elif name=='wA0y1':mm(0,-s.I*r**3/2)
 elif name=='wAy0':
  f=(r*r*t+1)**2*((r*r+1)*t+1);mm(None,-s.I*r**9*f/2);mm(0,(1-s.I)*r**12*t**3/2);a1=3*r*r+1;a2=3*r**4+2*r*r;inv=1-a1*t+(a1*a1-a2)*t*t;quot=s.cancel((s.expand(inv*f)-1)/t**3);assert s.denom(quot)==1 and s.expand(inv*f-quot*t**3-1)==0
 elif name=='D0r1':
  q=y-1;ell=h+y;m0=mm(None,-16*s.I*k**3*q*(h+1)*(ell-1));m1=mm(0,-16*k**3*q*h*ell);assert s.expand(m0/(-16*s.I)-m1/(-16)-k**3*q*q)==0
 elif name=='w0A1r1':
  q=x-2*t-1;ell=x-t;m0=mm(None,-16*s.I*q*(t+1)*(ell-1));m1=mm(0,-16*q*t*ell);assert s.expand(m0/(-16*s.I)-m1/(-16)-q*q)==0
 else:
  pp=h if name=='D0r1y1'else t;cc=(8+8*s.I)*(k**3 if name=='D0r1y1'else 1);m0=mm(None,cc*(pp+1)**2);m1=mm(0,-cc*pp**2);assert s.expand((1-2*pp)*m0-(2*pp+3)*m1-cc)==0
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for value,(j,l)in zip(N.T*s.Matrix(z),ij):T[j,l]=value;T[l,j]=-value
 C=(phase*T*phase).applyfunc(s.expand);assert C==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,l,m,p=ix;return s.expand(C[j,l]*C[m,p]-C[j,m]*C[l,p]+C[j,p]*C[l,m])
 rad=[(-1)**j*pf4(tuple(l for l in range(5)if l!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+l]for j in range(5)))==0 for l in range(6));print('FULL_KERNEL_COMPLETE_COVER_AND_H_ZERO_PASS',name,n,flush=True)
# All original graph coefficients, the two common-root shifts, and sign symmetry.
al,be,ga,de,ep,ze,z0,qq,AA=s.symbols('al be ga de ep ze z0 qq AA')
def graph(rr,aa,bb,gg,dd,ee,zz):return[a*(c-b),a*(d-rr*b),b*d+aa*a*a+bb*a*b,c*d+gg*a*a+dd*a*b,b*c+d*d+ee*a*a+zz*a*b]
def equiv(U,V,subs,expected_det):
 ZS=s.Matrix.hstack(*map(tensor_quad,V));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(subs,simultaneous=True)))for q in U]);symbols=set().union(*(q.free_symbols for q in V))-set(Y);point={v:0 for v in symbols};point[r]=2;rows=list(ZS.subs(point).T.rref()[1]);assert len(rows)==5;T=(ZS[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZS*T-ZT).applyfunc(s.cancel)==s.zeros(16,5)and s.cancel(T.det()-expected_det)==0
U=graph(r,al,be,ga,de,ep,ze);V=graph(r,al+be*z0+r*z0*z0,be+2*r*z0,ga+de*z0+r*z0*z0,de+2*r*z0,ep+ze*z0+(1+r*r)*z0*z0,ze+2*(1+r*r)*z0);equiv(U,V,{b:b+z0*a,c:c+z0*a,d:d+r*z0*a},1)
expected=model(r,al-be*be/(4*r),ga-de*be/(2*r)+be*be/(4*r),de-be,ep-ze*be/(2*r)+(1+r*r)*be*be/(4*r*r),ze-(1+r*r)*be/r);assert all(s.cancel(q.subs(z0,-be/(2*r))-p)==0 for q,p in zip(V,expected))
U=model(r,t,v,w,x,y);V=model(r,AA*AA*t,AA*AA*v,AA*w,AA*AA*x,AA*y);assert all(s.expand(q.subs(a,AA*a)-scale*p)==0 for q,p,scale in zip(U,V,[AA,AA,1,1,1]));equiv(U,model(-r,-t,-v,-w,x,y),{d:-d},-1)
U=model(r,-r*qq*qq,qq-r*qq*qq,1,x,y);V=graph(r,0,-2*r*qq,0,1-2*r*qq,x-y*qq+(1+r*r)*qq*qq,y-2*(1+r*r)*qq);equiv(U,V,{b:b-qq*a,c:c-qq*a,d:d-r*qq*a},1)
U=model(r,t,t+qq,1,(r+1/r)*t+y*qq,y);V=shifted(r,t+r*qq*qq,-2*r*qq,r*y);equiv(U,V,{b:b-qq*a,c:c-qq*a,d:d-r*qq*a},1/r)
# The fifth graph column is multiplied by r in the B=1 normalization.
U=model(r,t,t,0,((r*r+1)*t+1)/r,0);equiv(U,models[5][1],{},1/r)
ss=s.symbols('ss');assert s.expand(w*w*(r*ss*ss+t)-r*(w*ss-A)*(A+w*ss)-Kap)==0;assert s.expand(w*(B+r*y*ss)-r*y*(A+w*ss)-Delta)==0;assert s.cancel((r*y*y*(r*ss*ss+t)).subs(ss,-B/(r*y))-(B*B+r*t*y*y))==0
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite exactly two-point support,first plane net N1=<bd,cd,bc+d²>.','conclusion':'Every N1 flag is excluded: this verifier handles all nonzero balanced directions; results316–321 cover the other flags.','full_polynomial_kernel_dimensions':[1,2,3,3,5,5,3,3,3,3],'covering_identity_count':8,'coverage':'All six graph coefficients; all finite parameter values; r=+/-1 and all apparent denominator loci; combined exhaustive plane-stabilizer flag classification.','limitations':['Independent audit and novelty search remain pending.','N2,N3,plane-intersection dimension1,one-point support,c0,and other spectra remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: first two-point plane net completely excluded')
