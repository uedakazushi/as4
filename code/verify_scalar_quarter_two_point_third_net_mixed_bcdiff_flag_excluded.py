"""Exclude the N3 finite two-point square-free flag <a(b-c),ad> with every graph coefficient and boundary."""
import json,gzip,math,sympy as s
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_mixed_bcdiff_flag_excluded';proof=json.loads(gzip.decompress((ROOT/'research_inputs'/f'{SLUG}_witness.json.gz').read_bytes()));a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
def V(qq,tt,uu,vv,ww,xx,yy):return[a*(c-qq*b),a*d,b*c+tt*a*a+uu*a*b,d*(b-c)+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]
def G(qq,tt,vv,ww,xx,yy):return V(qq,tt,0,vv,ww,xx,yy)
def G0(tt,uu,vv,ww,xx,yy):return V(0,tt,uu,vv,ww,xx,yy)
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





def Vbc(tt,uu,vv,ww,xx,yy=0):return[a*(b-c),a*d,b*c+tt*a*a+uu*a*b,c*d+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]
def primitive(p):
 if not p:return p
 cc=p.coeffs();num=0;den=1
 for co in cc:num=math.gcd(num,int(co.numerator));den=math.lcm(den,int(co.denominator))
 return p*fmpq(den,num)
JJ=t+x*x-x
models=[
 ('w1y1',Vbc(t,0,0,1,x,1),[t,x],4,-2*x*x*JJ**3,4*s.I*x*x*JJ),
 ('w1y1_x0',Vbc(t,0,0,1,0,1),[t],4,2,4*s.I*t**3),
 ('w1y1_J0',Vbc(x-x*x,0,0,1,x,1),[x],4,-4,8*s.I*x**3),
 ('w1y0t1',Vbc(1,0,0,1,x,0),[x],4,x*x*(x-1)**2,4*s.I*x**3*(x-1)),
 ('w1y0t1_x0',Vbc(1,0,0,1,0,0),[t],5,1,2-2*s.I),
 ('w1y0t1_x1',Vbc(1,0,0,1,1,0),[t],4,1,8),
 ('w1y0t0',Vbc(0,0,0,1,x,0),[x],4,x-1,4*s.I*x**3*(x-1)),
 ('w1y0t0_x1',Vbc(0,0,0,1,1,0),[t],4,1,8),
 ('w0y1v1',Vbc(0,u,1,0,0,1),[u],4,-4,-8*s.I),
 ('w0y1v0',Vbc(1,u,0,0,0,1),[u],5,1,(1-s.I)/4),
 ('w0y0v1x0',Vbc(0,0,1,0,0,0),[t],5,9,-6-6*s.I),
 ('w0y0v1x1',Vbc(0,0,1,0,1,0),[t],4,2,4*s.I),
 ('w0y0v0t0',Vbc(0,0,0,0,1,0),[t],5,1,(1-s.I)/4),
 ('w0y0v0t1',Vbc(1,0,0,0,1,0),[t],5,1,(1-s.I)/4)
];assert len(proof['families'])==14;identity_count=0;pf_counts={};hzero=[]
for rec,(tail,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 name='N3_sf_bcdiff_'+tail;assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);ctx=fmpq_mpoly_ctx.get(list(map(str,pars+list(vv))))
 def fp(e):return fmpq_mpoly(str(e).replace('**','^'),ctx)
 CC=[[fp(v)for v in row]for row in C.tolist()];zero=ctx.constant(0);one=ctx.constant(1)
 @lru_cache(None)
 def pf(ix):
  if not ix:return one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[primitive(pf(ix))for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[primitive(sum((rad[j]*CC[j][5+k]for j in range(5)),zero))for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[fp(v)for v in pfrec['pfaffians']]and H==[fp(v)for v in pfrec['H']];pf_counts[name]=len(P)
 targets=[h*h for h in H];actual=[zero for _ in targets]
 for j,k,e in rec['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]=actual[k]+P[j]*fp(e)
 assert actual==targets;identity_count+=len(targets);print('FULL_KERNEL_AND_ALL_H_SQUARES_PASS',name,len(P),flush=True)
assert identity_count==54 and len(hzero)==5
# Exact six-parameter graph, two-parameter shear and torus.
L,X,al,be=s.symbols('L X al be');base=Vbc(t,u,v,w,x,y);rows=[1,3,6,11,15]
newpars=[t+u*L+L*L-X*(v+w*L),u+2*L-X*w,v+w*L,w,x+y*L,y];moved=Vbc(*newpars);ZZ=s.Matrix.hstack(*map(tensor_quad,moved));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(e.subs({b:b+X*d+L*a,c:c+L*a},simultaneous=True)))for e in base]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.expand)==s.zeros(16,5)and TT.det()==1
scaled=Vbc(al**2*t/be**2,al*u/be,al**2*v/be,al*w,al**2*x,al*be*y);assert all(s.cancel(e.subs({a:al*a,b:be*b,c:be*c},simultaneous=True)-fac*f)==0 for e,f,fac in zip(base,scaled,[al*be,al,be**2,be,1]))
assert [s.expand(e.subs({a:1,c:b,d:0},simultaneous=True))for e in base]==[0,0,b*b+t+u*b,v+w*b,x+y*b]
def tor(tt,uu,vv,ww,xx,yy,av,bv):
 av,bv=map(s.sympify,[av,bv]);return list(map(s.cancel,[av**2*tt/bv**2,av*uu/bv,av**2*vv/bv,av*ww,av**2*xx,av*bv*yy]))
def same(actual,expected):assert all(s.cancel(e-f)==0 for e,f in zip(actual,expected))
# w!=0: first kill u,v, then set w=1.
same([e.subs({L:-v/w,X:(u-2*v/w)/w},simultaneous=True)for e in newpars],[t-u*v/w+v*v/w**2,0,0,w,x-y*v/w,y])
same(tor(t,0,0,w,x,y,1/w,1),[t/w**2,0,0,1,x/w**2,y/w])
same(tor(t,0,0,1,x,y,1,1/y),[t*y*y,0,0,1,x,1])
same(tor(be**2,0,0,1,x,0,1,be),[1,0,0,1,x,0])
assert [e.subs({a:1,b:0,c:0,d:0},simultaneous=True)for e in Vbc(0,0,0,1,0,y)]==[0]*5
# w=0,y!=0: set x=0, then v!=0 permits killing t.
same([e.subs({w:0,L:-x/y,X:0},simultaneous=True)for e in newpars],[t-u*x/y+x*x/y**2,u-2*x/y,v,0,0,y])
same([e.subs({w:0,x:0,L:0,X:t/v},simultaneous=True)for e in newpars],[0,u,v,0,0,y])
same(tor(0,u,v,0,0,1/(al**3*v),al,al**2*v),[0,u/(al*v),1,0,0,1])
# v=0 forces t!=0 after x=0; a nonzero fourth root sets t=y=1.
same(tor(1/(al**4*y*y),u,0,0,0,y,al,1/(al*y)),[1,al**2*y*u,0,0,0,1])
assert [e.subs({a:1,b:0,c:0,d:0},simultaneous=True)for e in Vbc(0,u,0,0,0,y)]==[0]*5
# w=y=0,v!=0: kill t,u and normalize v and each nonzero x.
same([e.subs({w:0,y:0,L:-u/2,X:(t-u*u/4)/v},simultaneous=True)for e in newpars],[0,0,v,0,x,0])
same(tor(0,0,v,0,1/al**2,0,al,al**2*v),[0,0,1,0,1,0]);same(tor(0,0,v,0,0,0,1,v),[0,0,1,0,0,0])
# w=y=v=0: kill u; x=0 gives an extra root of b²+t, so x!=0.
same([e.subs({w:0,y:0,v:0,L:-u/2,X:0},simultaneous=True)for e in newpars],[t-u*u/4,0,0,0,x,0])
same(tor(be**2/al**2,0,0,0,1/al**2,0,al,be),[1,0,0,0,1,0]);same(tor(0,0,0,0,1/al**2,0,al,1),[0,0,0,0,1,0])
# All second,third and fourth roots used above exist and are nonzero.
# w=y=1: the only extra-point condition is t=x=0; J=0 gives t=x-x².
assert s.expand(JJ.subs(t,x-x*x))==0
# Thus the generic chart xJ!=0 and the two boundary charts x=0,t!=0 and J=0,x!=0 cover all allowed values.
# w=1,y=0,t=0 needs x!=0; t=1 allows all x, including separate 0 and 1 kernels.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly two support points,N3 plane restriction,U intersect aV=<a(b-c),ad>.','conclusion':'All graph coefficients and all boundary cases are excluded.','full_polynomial_kernel_count':14,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'H_identically_zero_family_count':len(hzero),'coverage':'Full two-parameter shear and torus;all nine normalized families and every exceptional determinant locus;fourteen complete kernels;54 polynomial H-square identities.','limitations':['Finite exactly-two-point support is essential.','Independent audit and novelty search remain pending.','Plane restriction dimension four and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: mixed bcdiff flag excluded')
