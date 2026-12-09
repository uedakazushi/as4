"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_fat_net_transverse_cd_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
models={
 'fat_free_cd_square_axis':([a*c,a*d,c*c,c*d+a*b,d*d+a*a],7,1,(1+s.I)/2),
 'fat_free_cd_square_other':([a*c,a*d,c*c,c*d+a*a,d*d+a*b],7,2,(-1+s.I)/2),
 'fat_free_cd_nonsquare_axis':([a*c,a*d,c*c+a*b,c*d,d*d+a*a],7,2,(1+s.I)/8),
 'fat_free_cd_nonsquare_other':([a*c,a*d,c*c+a*b,c*d,d*d+a*a+a*b],7,4,-(1+s.I)/16)
};assert len(proof['families'])==4;identity_count=0;pf_counts={};hzero=[];checked=[];hilbert_bounds={}
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 for ident in [j for j in proof['identities']if j['family']==name]:
  extra=[rr.from_expr(s.sympify(v))for v in ident['extra']];generators=P+extra;gs=[rr.from_expr(s.sympify(v))for v in ident['g']]or[rr.one];bases=[g*h for g in gs for h in H];assert len(bases)==len(ident['exponents']);targets=[v**e for v,e in zip(bases,ident['exponents'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(generators)and 0<=k<len(targets);actual[k]+=generators[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',ident['name'],len(targets),flush=True)
 if tail=='fat_free_cd_square_axis':
  sub={vv[1]:0,vv[5]:0};hh=[s.factor(h.subs(sub))for h in hs];assert hh==[vv[3]*vv[6]**2,-2*vv[0]*vv[6]**2,-vv[4]*vv[6]**2,0,0,-2*vv[3]*vv[6]**2]
  target=2*vv[6]**2*(vv[0]*vv[6]+vv[2]*vv[3]);assert s.expand(target)in [s.expand(s.sympify(p).subs(sub))for p in pfrec['pfaffians']]
  p,q,r=s.symbols('p q r');sub.update({vv[6]:1,vv[0]:-p*q,vv[2]:p,vv[3]:q,vv[4]:r});FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
  field=GaussianField([p,q,r]);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(FF[:,j])if v]for j in range(11)];dims=hilbert(rels,field,5)[0];assert dims==[1,4,10,20,35,62];hilbert_bounds[tail]=dims
 elif tail=='fat_free_cd_nonsquare_axis':
  sub={vv[0]:0,vv[4]:0,vv[2]:vv[5]/2};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
  hh=[s.factor(h.subs(sub,simultaneous=True))for h in hs];assert all(s.expand(h.subs(vv[5],0))==0 for h in hh)
  assert all(FF[k,j]==0 for j in [2,5]for k in range(16)if k not in [3,12])
  assert s.expand(FF[[3,12],[2,5]].det()-2*s.I*vv[5]**2)==0
 elif tail=='fat_free_cd_nonsquare_other':
  sub={vv[3]:0,vv[5]:0};FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);hh=[s.factor(h.subs(sub))for h in hs]
  assert all(s.expand(h.subs({vv[0]:0,vv[1]:0}))==0 for h in hh)
  aa=s.Matrix([1,0,0,0]);ell=s.Matrix([0,0,vv[0],vv[1]]);av=s.kronecker_product(aa,ell);va=s.kronecker_product(ell,aa)
  assert (FF[:,4]+FF[:,2]-2*(1-s.I)*av-2*(1+s.I)*va).applyfunc(s.expand)==s.zeros(16,1)
  assert (FF[:,5]+(1+s.I)*av+(1-s.I)*va).applyfunc(s.expand)==s.zeros(16,1)
  assert s.det(s.Matrix([[2*(1-s.I),2*(1+s.I)],[-(1+s.I),-(1-s.I)]]))==8*s.I
 else:assert tail=='fat_free_cd_square_other'
assert identity_count==48 and not hzero and set(checked)==set(models)
def V(t,u,v,w,x,y):return[a*c,a*d,c*c+t*a*a+u*a*b,c*d+v*a*a+w*a*b,d*d+x*a*a+y*a*b]
L,X,al,be,ga,de=s.symbols('L X al be ga de')
def space(source,target,change):
 A=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(change,simultaneous=True)))for q in source]);B=s.Matrix.hstack(*map(tensor_quad,target));rows=[2,3,10,11,15];T=(B[rows,:].inv()*A[rows,:]).applyfunc(s.cancel);assert (B*T-A).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return T
assert space(V(t,u,v,w,x,y),V(t+L*u,u,v+L*w,w,x+L*y,y),{b:b+L*a}).det()==1
space(V(t,u,v,w,x,y),V(al*al*t/(ga*ga),al*be*u/(ga*ga),al*al*v/(ga*de),al*be*w/(ga*de),al*al*x/(de*de),al*be*y/(de*de)),{a:al*a,b:be*b,c:ga*c,d:de*d})
space(V(t,u,0,0,x,y),V(x,y,0,0,t,u),{c:d,d:c})
# Square common kernel c²; the triangular action is exact modulo that generator.
assert space(V(0,0,v,w,x,y),V(0,0,v,w,x-2*X*v,y-2*X*w),{d:d+X*c}).det()==1
assert s.cancel((y-2*X*w).subs(X,y/(2*w)))==0
assert s.cancel((x-2*X*v).subs(X,y/(2*w))-(x-v*y/w))==0
assert s.cancel((v+L*w).subs(L,-v/w))==0
# Explicit nonzero square roots and diagonal normalizations for the four cases.
space(V(0,0,0,w,de*de,0),V(0,0,0,1,1,0),{c:w*c/de,d:de*d})
space(V(0,0,v,0,0,y),V(0,0,1,0,0,1),{b:b/y,c:v*c})
space(V(0,ga*ga,0,0,de*de,0),V(0,1,0,0,1,0),{c:ga*c,d:de*d})
space(V(t,ga*ga,0,0,x,de*de),V(t/(ga*ga),1,0,0,x/(de*de),1),{c:ga*c,d:de*d})
space(V(0,1,0,0,al*al,1),V(0,1,0,0,1,1),{a:a/al,b:al*b})
# If the two coefficient vectors are proportional, the excluded extra point is explicit.
assert [s.expand(q.subs({a:1,b:-L,c:0,d:0},simultaneous=True))for q in V(L*u,u,L*w,w,L*y,y)]==[0]*5
assert all(s.diff(q,b)==0 for q in V(t,0,v,0,x,0))
# Their independent common kernel in Sym²<c,d> is either a square or a nonsquare.
assert all(q.subs({a:0,b:1,c:0,d:0})==0 for U,_,_,_ in models.values()for q in U)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,one-support fat3 plane net and square-free flag U∩aV=<ac,ad>.','conclusion':'All graph parameters are excluded.','full_kernel_count':4,'polynomial_identity_count':48,'hilbert_lower_bounds':hilbert_bounds,'coverage':'Two-dimensional binary quadratic coefficient pencil with a marked nonzero coefficient;two common-kernel ranks and all zero/nonzero marked cases.','limitations':['The other square-free flag <ab,ac> remains incomplete.','Other one-support plane nets,independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: transverse cd flag of the one-support fat net excluded')
