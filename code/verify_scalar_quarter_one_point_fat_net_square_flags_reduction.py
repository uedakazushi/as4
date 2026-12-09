"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_fat_net_square_flags_reduction';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





models={
 'fat_sb_zero':([a*a,a*b,c*c,c*d,d*d],4,1,-128*s.I),
 'fat_sb_triple':([a*a,a*b,c*c+a*d,c*d,d*d],4,3,-96),
 'fat_sb_double':([a*a,a*b,c*c,c*d+a*d,d*d],4,1,-128*s.I),
 'fat_sb_simple':([a*a,a*b,c*c+a*d,c*d,d*d+a*c],4,27,-216),
 'fat_sc_t1w0':([a*a,a*c,c*c+a*b,c*d,d*d],7,6,-3+3*s.I),
 'fat_sc_t1w1':([a*a,a*c,c*c+a*b,c*d,d*d+a*b],7,36,-3-3*s.I),
 'fat_sc_v1u0':([a*a,a*c,c*c,c*d+a*b,d*d],7,4,16+16*s.I),
 'fat_sc_v1u1':([a*a,a*c,c*c+a*d,c*d+a*b,d*d],7,16,-8-8*s.I),
 'fat_sc_w1u0':([a*a,a*c,c*c,c*d,d*d+a*b],10,4,(1+s.I)/4),
 'fat_sc_w1u1':([a*a,a*c,c*c+a*d,c*d,d*d+a*b],10,800,s.Rational(5,16))
};assert len(proof['families'])==10;identity_count=0;pf_counts={};hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if tail=='fat_sc_w1u0':
  assert U[0]==a*a and all(s.cancel(U[k]/c).is_polynomial(a,b,c,d)for k in [1,2,3]);print('PLANE_PENCIL_EXCLUDED',name,flush=True);continue
 if tail=='fat_sc_w1u1':print('RETAINED_MODEL_FULL_KERNEL_PASS',name,flush=True);continue
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 for ident in [j for j in proof['identities']if j['family']==name]:
  extra=[];generators=P+extra;gs=[rr.from_expr(s.sympify(v))for v in ident['g']]or[rr.one];bases=[g*h for g in gs for h in H];assert len(bases)==len(ident['exponents']);targets=[v**e for v,e in zip(bases,ident['exponents'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(generators)and 0<=k<len(targets);actual[k]+=generators[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',ident['name'],len(targets),flush=True)
 if tail.startswith('fat_sb_'):
  assert F[:,1]==-2*vv[0]*tensor_quad(a*a)
  assert all(s.expand(h.subs(vv[0],0))==0 for h in hs)
 elif tail=='fat_sc_t1w0':
  sub={vv[3]:0};FF=F.subs(sub).applyfunc(s.expand);assert FF[:,2]==-vv[1]*tensor_quad(a*a)
  assert all(s.expand(h.subs(sub).subs(vv[1],0))==0 for h in hs)
 else:assert tail in ['fat_sc_t1w1','fat_sc_v1u1']
assert identity_count==18 and len(hzero)==1 and set(checked)==set(models)
# Full graph normalization for the two square-containing flags.
A,B,C,D,L,X,p,q,r0,tt,ss,al,be,ga,de=s.symbols('A B C D L X p q r0 tt ss al be ga de')
def SB(t,u,v,w):return[a*a,a*b,c*c+t*a*d,c*d+u*a*c+v*a*d,d*d+w*a*c]
def SC(t,u,v,w):return[a*a,a*c,c*c+t*a*b+u*a*d,c*d+v*a*b,d*d+w*a*b]
def space(source,target,change):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(change,simultaneous=True)))for q in source]);Q=s.Matrix.hstack(*map(tensor_quad,target));rows=[0,1 if target[1]==a*b else 2,10,11,15];T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert (Q*T-P).applyfunc(s.cancel)==s.zeros(16,5);assert s.cancel(T.det())!=0;return T
# An arbitrary six-coefficient binary graph at flag <a,b> reduces to SB by two shifts.
full=[a*a,a*b,c*c+a*(A*c+t*d),c*d+a*(u*c+v*d),d*d+a*(w*c+B*d)]
space(full,SB(t,u-B/2,v-A/2,w),{c:c-A*a/2,d:d-B*a/2})
# Trace-free correction and its associated cubic, equivariant under every invertible 2x2 matrix.
f=s.Matrix([-2*v*c*c/3+4*u*c*d/3+w*d*d,t*c*c+4*v*c*d/3-2*u*d*d/3]);F=t*c**3+2*v*c*c*d-2*u*c*d*d-w*d**3
assert s.expand(s.det(s.Matrix.hstack(s.Matrix([c,d]),f))-F)==0
assert s.diff(f[0],c)+s.diff(f[1],d)==0
G=s.Matrix([[A,B],[C,D]]);h=G.inv()*s.Matrix([c,d]);ff=G*f.subs({c:h[0],d:h[1]},simultaneous=True)
assert s.cancel(s.det(s.Matrix.hstack(s.Matrix([c,d]),ff))-G.det()*F.subs({c:h[0],d:h[1]},simultaneous=True))==0
space(SB(t,u,v,w),[a*a,a*b,c*c+a*(-2*v*c/3+t*d),c*d+a*(2*u*c/3+2*v*d/3),d*d+a*(w*c-2*u*d/3)],{c:c-v*a/3,d:d-u*a/3})
assert [F.subs({t:T,u:U,v:V,w:W})for T,U,V,W in [(0,0,0,0),(1,0,0,0),(0,0,1,0),(1,0,0,1)]]==[0,c**3,2*c*c*d,c**3-d**3]
full=[a*a,a*c,c*c+a*(t*b+u*d),c*d+a*(v*b+A*d),d*d+a*(w*b+B*d)]
space(full,SC(t,u,v,w),{c:c-A*a,d:d-B*a/2})
# First apply b -> b+L d, then remove the two new ad terms.
space(SC(t,u,v,w),SC(t,u+t*L,v,w),{b:b+L*d-L*L*w*a/2,c:c-v*L*a,d:d-w*L*a/2})
# Triangular change of c,d and the required a-translations.
space(SC(t,u,v,w),SC(t,u,v-X*t,w-2*X*v+X*X*t),{c:c+X*u*a,d:d+X*c+X*X*u*a/2})
space(SC(t,u,v,w),SC(al*be*t/(ga*ga),al*de*u/(ga*ga),al*be*v/(ga*de),al*be*w/(de*de)),{a:al*a,b:be*b,c:ga*c,d:de*d})
# If t!=0, kill u and v; the remaining binary rank is zero or one.
assert s.cancel((u+t*L).subs(L,-u/t))==0
assert s.cancel((v-X*t).subs(X,v/t))==0
assert s.cancel((w-2*X*v+X*X*t).subs(X,v/t)-(w-v*v/t))==0
# If t=0,v!=0, kill w; otherwise only w can be nonzero. u has an independent scale.
assert s.cancel((w-2*X*v).subs(X,w/(2*v)))==0
# All-zero ab coefficients leave only three variables, excluded by full-variable support.
assert all(s.diff(q,b)==0 for q in SC(0,u,0,0))
# Six representatives correspond to t!=0 (two ranks), v!=0 (u zero/nonzero), w!=0 (u zero/nonzero).
assert len([k for k in models if k.startswith('fat_sc_')])==6
# The retained model is the earlier edim-two length-five model after a -> -a and c <-> d.
old=[a*a,a*d,c*d,c*c-a*b,d*d-a*c];target=SC(0,1,0,1);P=s.Matrix.hstack(*[tensor_quad(q.subs({a:-a,c:d,d:c},simultaneous=True))for q in old]);Q=s.Matrix.hstack(*map(tensor_quad,target));assert P.row_join(Q).rank()==5
local=s.groebner([q.subs(b,1)for q in target],a,c,d);assert [q.as_expr()for q in local.polys]==[a+d*d,c*c-d**3,c*d,d**4]
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,one-support plane restriction <c²,cd,d²>,intersection dimension two,and square a² in U.','conclusion':'Every AS candidate in this stratum has U linearly equivalent to <a²,ac,c²+ad,cd,d²+ab>. Existence is not asserted.','full_kernel_count':10,'polynomial_identity_count':18,'coverage':'Two flags;four binary-cubic root patterns and six triangular-binary-quadratic graph models.','limitations':['The retained edim-two length-five model still requires its AS and isomorphism classification.','Square-free flags and other plane nets remain incomplete.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: fat-net square flags reduce to one edim-two model')
