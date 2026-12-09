"""Exclude the N3 finite two-point square-free flag <ab,a(c-d)> with every graph coefficient and boundary."""
import json,gzip,math,sympy as s
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_mixed_bcd_flag_excluded';proof=json.loads(gzip.decompress((ROOT/'research_inputs'/f'{SLUG}_witness.json.gz').read_bytes()));a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





def Vbc(tt,uu,vv,ww,xx,yy=0):return[a*b,a*(c-d),b*c+tt*a*a+uu*a*d,c*d+vv*a*a+ww*a*d,d*d+xx*a*a+yy*a*d]
def primitive(p):
 if not p:return p
 cc=p.coeffs();num=0;den=1
 for co in cc:num=math.gcd(num,int(co.numerator));den=math.lcm(den,int(co.denominator))
 return p*fmpq(den,num)
AA=t-v+x;KK=-t*v+t*x-x;DD=(v-x)**2+x
models=[
 ('u1w1',Vbc(t,1,v,1,x),[t,v,x],4,8*AA**2*KK**3,8*s.I*AA**2*KK),
 ('u1w1_A0',Vbc(t,1,t+x,1,x),[t,x],4,8,-8*s.I*(t*t+x)**3),
 ('u1w1_K0_patch',Vbc(t,1,(t-1)*v,1,t*v),[t,v],4,-4,8*(t+v)**3),
 ('u0w1_t1',Vbc(1,0,v,1,x),[v,x],4,-8*(x-v)**3,8*s.I*(x-v)),
 ('u0w1_t1_vx',Vbc(1,0,x,1,x),[x],4,-4,8),
 ('u0w1_t0',Vbc(0,0,v,1,x),[v,x],5,-2,-(1+s.I)*x*(x-v)*DD**2/2),
 ('u0w1_t0_x0',Vbc(0,0,v,1,0),[v],5,-2,-v**6),
 ('u0w1_t0_vx',Vbc(0,0,x,1,x),[x],5,-2,-x**3),
 ('u1w0_t1',Vbc(1,1,v,0,x),[v,x],4,-(x-v)**2,8*s.I*(x-v)**3),
 ('u1w0_t1_vx',Vbc(1,1,x,0,x),[x],5,-2,4*s.I*(x+1)**3),
 ('u1w0_t0v1',Vbc(0,1,1,0,x),[x],4,4*(x-1)**3,8*s.I*(x-1)**4),
 ('u1w0_t0v1_x1',Vbc(0,1,1,0,1),[t],5,2,-4),
 ('u1w0_t0v0',Vbc(0,1,0,0,1),[t],4,4,8*s.I),
 ('u0w0_t1v1',Vbc(1,0,1,0,x),[x],4,8*(x-1)**2,8*s.I*(x-1)**3),
 ('u0w0_t1v1_x1',Vbc(1,0,1,0,1),[t],5,2,2+2*s.I),
 ('u0w0_t1v0x0',Vbc(1,0,0,0,0),[t],5,2,4*s.I),
 ('u0w0_t1v0x1',Vbc(1,0,0,0,1),[t],4,8,8*s.I),
 ('u0w0_t0',Vbc(0,0,x+1,0,x),[x],5,-2,-x-1),
 ('u0w0_t0_patch',Vbc(0,0,x+1,0,x),[x],5,-2,(1+s.I)*x/2)
];assert len(proof['families'])==19;identity_count=0;pf_counts={};hzero=[]
for rec,(tail,U,pars,n,kdet,mdet)in zip(proof['families'],models):
 name='N3_sf_bcd_'+tail;assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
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
assert identity_count==60 and len(hzero)==9
# Exact full graph transformations and exhaustive normalization.
L,al,be=s.symbols('L al be');base=Vbc(t,u,v,w,x,y);rows=[1,2,6,11,15]
moved=Vbc(t+u*L,u,v+w*L+L*L,w+2*L,x+y*L+L*L,y+2*L);ZZ=s.Matrix.hstack(*map(tensor_quad,moved));ZT=s.Matrix.hstack(*[tensor_quad(s.expand(e.subs({c:c+L*a,d:d+L*a},simultaneous=True)))for e in base]);TT=(ZZ[rows,:].inv()*ZT[rows,:]).applyfunc(s.cancel);assert(ZZ*TT-ZT).applyfunc(s.expand)==s.zeros(16,5)and TT.det()==1
newpars=[t+u*L,u,v+w*L+L*L,w+2*L,x+y*L+L*L,y+2*L];assert all(s.cancel(e.subs(L,-y/2)-f)==0 for e,f in zip(newpars,[t-u*y/2,u,v-w*y/2+y*y/4,w-y,x-y*y/4,0]))
scaled=Vbc(al**2*t/be,al*u/be,al**2*v,al*w,al**2*x,al*y);assert all(s.cancel(e.subs({a:al*a,b:be*b},simultaneous=True)-fac*f)==0 for e,f,fac in zip(base,scaled,[al*be,al,be,1,1]))
assert [s.expand(e.subs({a:1,b:0,c:d},simultaneous=True))for e in Vbc(t,u,v,w,x)]==[0,0,t+u*d,d*d+v+w*d,d*d+x]
def tor(tt,uu,vv,ww,xx,av,bv):
 av,bv=map(s.sympify,[av,bv]);return list(map(s.cancel,[av**2*tt/bv,av*uu/bv,av**2*vv,av*ww,av**2*xx]))
def same(actual,expected):assert all(s.cancel(e-f)==0 for e,f in zip(actual,expected))
same(tor(t,u,v,w,x,1/w,u/w),[t/(u*w),1,v/w**2,1,x/w**2])
same(tor(t,0,v,w,x,1/w,t/w**2),[1,0,v/w**2,1,x/w**2]);same(tor(0,0,v,w,x,1/w,1),[0,0,v/w**2,1,x/w**2])
same(tor(t,u,v,0,x,u/t,u**2/t),[1,1,u**2*v/t**2,0,u**2*x/t**2])
same(tor(0,u,1/al**2,0,x,al,al*u),[0,1,1,0,al**2*x]);same(tor(0,u,0,0,1/al**2,al,al*u),[0,1,0,0,1])
same(tor(t,0,1/al**2,0,x,al,al**2*t),[1,0,1,0,al**2*x]);same(tor(t,0,0,0,1/al**2,al,al**2*t),[1,0,0,0,1]);same(tor(t,0,0,0,0,1,t),[1,0,0,0,0])
same(tor(0,0,x+1/al**2,0,x,al,1),[0,0,al**2*x+1,0,al**2*x])
# All roots chosen for normalization are nonzero; algebraic closedness supplies them.
# u=w=1: the two determinant loci have complete polynomial parametrizations.
assert s.expand(KK.subs(v,t+x))==-t*t-x
assert s.expand(KK.subs({v:(t-1)*u,x:t*u},simultaneous=True))==0
assert s.expand(AA.subs({v:(t-1)*u,x:t*u},simultaneous=True))==t+u
assert s.expand(x-t*(x-v))==-KK
assert s.expand(v-(t-1)*(x-v))==-KK
# On KK=0, u=x-v gives exactly x=t*u, v=(t-1)*u.
assert [s.expand((d*d+vv+ww*d).subs(d,-tt))for tt,vv,ww in [(t,t+x,1),(t,(t-1)*u,1)]]==[t*t+x,s.expand((t-1)*(t+u))]
assert s.expand((t*t+t*u)-(t-1)*(t+u))==t+u
# The preceding equality proves simultaneous vanishing forces t+u=0.
# u=0,w=1,t=0: eliminate d to obtain DD; its zero locus is precisely an extra point.
assert s.expand((d*d+x).subs(d,x-v))==DD.expand()
assert s.expand((d*d+v+d).subs(d,x-v)-(d*d+x).subs(d,x-v))==0
assert DD.subs(x,0)==v*v and DD.subs(v,x)==x
# u=1,w=0,t=1,v=x: the forbidden point d=-1 is exactly x=-1.
assert [s.expand(e.subs({a:1,b:0,c:-1,d:-1},simultaneous=True))for e in Vbc(1,1,-1,0,-1)]==[0]*5
# u=1,t=w=0: the omitted v=x=0 has the point d=0.
assert [e.subs({a:1,b:0,c:0,d:0},simultaneous=True)for e in Vbc(0,1,0,0,0)]==[0]*5
# u=w=t=0: v=x has a common root d²+x; v!=x is normalized above.
# The last family's two constraint minors cover all x, since (x+1)-x=1.
assert s.expand((x+1)-x)==1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with exactly two support points,N3 plane restriction,U intersect aV=<ab,a(c-d)>.','conclusion':'Every graph coefficient and every boundary case are excluded.','full_polynomial_kernel_count':19,'polynomial_identity_count':identity_count,'pfaffian_counts':pf_counts,'H_identically_zero_family_count':len(hzero),'coverage':'Exact shear and torus action;nineteen full kernels;ten all-H-square families and nine H-zero families;all exceptional loci including two global minor charts.','limitations':['Finite exactly-two-point support is essential.','Independent audit and novelty search remain pending.','The last mixed square-free flag,plane restriction dimension four,and other global strata remain incomplete.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: mixed bcd flag excluded')
