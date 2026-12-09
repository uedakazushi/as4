"""Classify U=<a²,ac,bc,cd,d²> by regular Ore extensions and full ordinary isomorphisms."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_ore_model_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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

from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
rec=proof['kernel'];U=[a*a,a*c,b*c,c*d,d*d];assert list(map(s.sympify,rec['U']))==U;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(10,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,10);assert detpoly(N[:,rec['kernel_pivot']],[t])==1;minor(M,rec,[t],-s.Rational(1,32),10)
z=s.symbols('z:10');T=s.zeros(11)
for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand);rec=proof['pf'];vv=s.symbols('xi:10');Tr=s.Matrix(rec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(rec['Cr']).applyfunc(s.expand);rr,*_=ring(vv,s.QQ);CC=[[rr.from_expr(e)for e in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==rec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in rec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in rec['H']];F=(Z*phaseinv*C).applyfunc(s.expand);identity_count=0;nonzero_count=0
def checklift(gens,targets,entries,polyring):
 global identity_count,nonzero_count
 actual=[polyring.zero for _ in targets]
 for j,k,e in entries:assert 0<=j<len(gens)and 0<=k<len(targets);actual[k]+=gens[j]*polyring.from_expr(s.sympify(e.replace('^','**')))
 assert actual==targets;identity_count+=len(targets);nonzero_count+=sum(bool(v)for v in targets)

assert len(P)==114;print('FULL_KERNEL_PASS',flush=True)
# Exact a/d interchange, with the same source coordinate action on every boundary.
G=s.zeros(4);G[0,3]=G[3,0]=G[1,1]=G[2,2]=1;G2=s.kronecker_product(G,G);rows=list(Z.T.rref()[1]);T=(Z[rows,:].inv()*(G2*Z)[rows,:]).applyfunc(s.expand);assert Z*T==G2*Z and T*T==s.eye(11)and T*phaseinv==phaseinv*T;Ct=(T*C*T.T).applyfunc(s.expand);new=[Ct[j,k]for j,k in rec['real_coordinate_indices']];assert new==[-vv[1],-vv[0],vv[9],-vv[7],vv[8],-vv[5],-vv[6],-vv[3],vv[4],vv[2]];assert(Ct-C.subs(dict(zip(vv,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(11)
for name,sub,gs in [('xi2',{vv[2]:1},[vv[j]for j in[4,6,8,9]]),('xi6',{vv[2]:0,vv[9]:0,vv[6]:1},[vv[j]for j in[4,5,8]])]:
 vs=[v for v in vv if v not in sub];rk,*_=ring(vs,s.QQ);PK=[rk.from_expr(s.expand(v.as_expr().subs(sub)))for v in P];HK=[rk.from_expr(s.expand(v.as_expr().subs(sub)))for v in H];targets=[rk.from_expr(g)*hh for g in gs for hh in HK];checklift(PK,targets,proof[name+'_witness'],rk);print('CHART_IDENTITIES_PASS',name,len(targets),flush=True)
aa=s.zeros(16,1);aa[0]=1;assert(F[:,2].subs({vv[2]:1,vv[4]:0,vv[6]:0,vv[8]:0,vv[9]:0})-2*aa).applyfunc(s.expand)==s.zeros(16,1)
# The closed locus has a rank-three block on a fixed quadric of normals, forcing vc and cv.
sub={vv[j]:0 for j in[2,6,9]};vs=[v for v in vv if v not in sub];rb,*_=ring(vs,s.QQ);Cb=C.subs(sub);cols=[0,2,4,7,8];cross=[1,3,6,10];B=Cb[cross,cols];recb=proof['block'];assert B==s.Matrix(recb['B']);assert Cb[[j for j in range(11)if j not in cross],cols]==s.zeros(7,5);PB=[rb.from_expr(v.as_expr().subs(sub).expand())for v in P if s.expand(v.as_expr().subs(sub))!=0];assert PB==[rb.from_expr(s.sympify(v))for v in recb['P']];HB=[s.expand(v.as_expr().subs(sub))for v in H];normals=[]
for ix in combinations(range(5),3):
 nn=s.Matrix([s.expand((-1)**j*B[[k for k in range(4)if k!=j],list(ix)].det())for j in range(4)]);assert(nn.T*B[:,list(ix)]).applyfunc(s.expand)==s.zeros(1,3);assert s.expand(nn[0]*nn[3]+nn[1]*nn[2])==0;normals.append(list(nn))
assert normals==[[s.sympify(v)for v in row]for row in recb['normals']];coeff=s.Matrix(recb['H_minor_coefficients']);assert(s.Matrix([sum(normals,[])])*coeff-s.Matrix([HB])).applyfunc(s.expand)==s.zeros(1,6);det4=[s.expand(B[:,list(ix)].det())for ix in combinations(range(5),4)];assert det4==list(map(s.sympify,recb['det4']));checklift(PB,list(map(rb.from_expr,det4)),proof['block_witness'],rb)
n0,n1,n2,n3=s.symbols('n0:4');lam=s.Matrix([n0-s.I*n2/2,n0+s.I*n2/2,n1-s.I*n3/2,n1+s.I*n3/2]);W=(Z*phaseinv)[:,cross];assert(lam.T*W[[2,8,11,14],:]-s.Matrix([[n0,n1,n2,n3]])).applyfunc(s.expand)==s.zeros(1,4);assert s.expand(s.Matrix([[lam[0],lam[3]],[lam[1],lam[2]]]).det()+s.I*(n0*n3+n1*n2))==0;print('ALL_CLOSED_BOUNDARIES_EXCLUDED_PASS',flush=True)
# Complete surviving source, polynomial in four parameters. No source relation columns are omitted.
p,q,r,ss=s.symbols('p q r ss');kap=p*q-r*ss;sub={vv[0]:p,vv[1]:q,vv[3]:r,vv[7]:ss,vv[6]:1}|{vv[j]:0 for j in[2,4,5,8,9]};CP=C.subs(sub,simultaneous=True).applyfunc(s.expand);FP=F.subs(sub,simultaneous=True).applyfunc(s.expand);assert all(s.expand(v.as_expr().subs(sub,simultaneous=True))==0 for v in P);hp=[s.expand(v.as_expr().subs(sub,simultaneous=True))for v in H];assert hp==[0,0,kap,0,0,0]
def relmat(pp,qq,rr,st):
 rels=[{4:1,1:-1,0:-s.I*rr,15:s.I*qq},{7:1,13:-1,0:s.I*pp,15:-s.I*st},{2:1,8:s.I},{3:1,12:-1},{6:1,9:s.I,2:2*s.I*rr,14:2*s.I*st},{11:1,14:-s.I}];R=s.zeros(16,6)
 for j,rel in enumerate(rels):
  for k,v in rel.items():R[k,j]=v
 return R
R=relmat(p,q,r,ss);piv=[4,7,2,3,6,11];assert R[piv,:].det()==1;assert(R*R[piv,:].inv()*FP[piv,:]-FP).applyfunc(s.expand)==s.zeros(16,11)
Rcanonical=(R*R[piv,:].inv()).applyfunc(s.expand);assert [Rcanonical[0,1]/s.I,Rcanonical[15,0]/s.I,-Rcanonical[0,0]/s.I,-Rcanonical[15,1]/s.I]==[p,q,r,ss]
# The symmetric projection has dimension exactly five for kap!=0; ad-da is its sole kernel.
flip=s.zeros(16)
for j in range(4):
 for k in range(4):flip[4*j+k,4*k+j]=1
SR=((s.eye(16)+flip)*R/2).applyfunc(s.expand);symrows=[0,15,2,6,11];symcols=[0,1,2,4,5];assert s.expand(SR[symrows,symcols].det()-(1+s.I)*kap/4)==0;assert SR[:,3]==s.zeros(16,1)
# Ore derivation on the quantum polynomial base with ordered variables a,d,c.
def add(*polys):
 out={}
 for poly in polys:
  for word,co in poly.items():out[word]=s.expand(out.get(word,0)+co)
 return {word:co for word,co in out.items()if co!=0}
def mul(PP,QQ):
 out={}
 for w,co in PP.items():
  for v,cc in QQ.items():out[w+v]=s.expand(out.get(w+v,0)+co*cc)
 return {w:co for w,co in out.items()if co!=0}
def scale(PP,co):return {w:s.expand(v*co)for w,v in PP.items()if s.expand(v*co)!=0}
def normal(PP):
 out={}
 for word,co in PP.items():
  power=sum(word[j]==2 and word[k]<2 for j in range(len(word))for k in range(j+1,len(word)));w=tuple(sorted(word));out[w]=s.expand(out.get(w,0)+co*s.I**power)
 return {w:co for w,co in out.items()if co!=0}
base=[{(1,0):1,(0,1):-1},{(2,0):1,(0,2):-s.I},{(2,1):1,(1,2):-s.I}];sig=[1,1,-s.I];delta=[{(0,0):s.I*r,(1,1):-s.I*q},{(0,0):-s.I*p,(1,1):s.I*ss},{(0,2):-2*s.I*r,(1,2):-2*s.I*ss}]
for rel in base:
 sigma={w:s.expand(co*sig[w[0]]*sig[w[1]])for w,co in rel.items()};der=add(*[scale(add(scale(mul({(w[0],):1},delta[w[1]]),sig[w[0]]),mul(delta[w[0]],{(w[1],):1})),co)for w,co in rel.items()]);assert normal(sigma)=={}and normal(der)=={}
print('UNIVERSAL_REGULAR_ORE_EXTENSION_PASS',flush=True)
# Full stabilizer of U: its only projective squares are a²,d², then c is fixed and b has only a,d shifts.
A,Bb,Cc,D=s.symbols('A Bb Cc D',nonzero=True);u0,v0=s.symbols('u0 v0');aa,bb,cc,dd=s.symbols('aa bb cc dd');ell=aa*a+bb*b+cc*c+dd*d;ep=s.Poly(s.expand(ell*ell),a,b,c,d);assert ep.coeff_monomial(b*b)==bb*bb and ep.coeff_monomial(c*c)==cc*cc and ep.coeff_monomial(a*d)==2*aa*dd
L0,L1,L2,L3=s.symbols('L0:4');L=L0*a+L1*b+L2*c+L3*d;assert s.Poly(a*L,a,b,c,d).coeff_monomial(a*b)==L1 and s.Poly(a*L,a,b,c,d).coeff_monomial(a*d)==L3;assert s.Poly(d*L,a,b,c,d).coeff_monomial(a*d)==L0;assert s.Poly(c*L,a,b,c,d).coeff_monomial(c*c)==L2
G=s.Matrix([[A,u0,0,0],[0,Bb,0,0],[0,0,Cc,0],[0,v0,0,D]]);assert G.det()==A*Bb*Cc*D;ZU=Z[:,:5];RU=ZU[[0,2,6,11,15],:];change=(RU.inv()*(s.kronecker_product(G,G)*ZU)[[0,2,6,11,15],:]).applyfunc(s.cancel);assert(s.kronecker_product(G,G)*ZU-ZU*change).applyfunc(s.expand)==s.zeros(16,5)
target=relmat(p*A*A/(Bb*D),q*D*D/(A*Bb),r*A/Bb,ss*D/Bb);image=s.kronecker_product(G,G)*R;assert(image-target*target[piv,:].inv()*image[piv,:]).applyfunc(s.cancel)==s.zeros(16,6)
Swap=s.zeros(4);Swap[0,3]=Swap[3,0]=Swap[1,1]=Swap[2,2]=1;image=s.kronecker_product(Swap,Swap)*R;target=relmat(q,p,ss,r);assert(image-target*target[piv,:].inv()*image[piv,:]).applyfunc(s.expand)==s.zeros(16,6)
# All torus orbits and all zero/nonzero boundary cases, including the residual stabilizers.
l,m=s.symbols('l m',nonzero=True);action=s.Matrix([l*l*p/m,m*m*q/l,l*r,m*ss]);assert[action[j].subs({l:1/r,m:1/ss},simultaneous=True).cancel()for j in range(4)]==[p*ss/r**2,q*r/ss**2,1,1];assert s.cancel((p*ss/r**2)*(q*r/ss**2)-1-kap/(r*ss))==0
assert[action[j].subs({ss:0,l:1/r,m:p/r**2},simultaneous=True).cancel()for j in range(4)]==[1,p*p*q/r**3,1,0];assert[action[j].subs({r:0,ss:0,m:l*l*p},simultaneous=True).cancel()for j in range(4)]==[1,l**3*p*p*q,0,0]
P0,Q0,h=s.symbols('P0 Q0 h');assert action.subs({p:P0,q:Q0,r:1,ss:1})[2:4,0]==s.Matrix([l,m]);assert action.subs({p:1,q:h,r:1,ss:0,l:1})[0]==1/m;assert action.subs({p:1,q:1,r:0,ss:0,m:l*l},simultaneous=True)==s.Matrix([1,l**3,0,0])
# The finite stabilizer at the isolated class is mu3 semidirect C2, with the indicated translation action.
om=s.symbols('om');Om=s.diag(om,1,1,om**2);gb=s.groebner([om**2+om+1],om)
def modzero(MM):return all(gb.reduce(s.expand(v))[1]==0 for v in MM)
assert modzero(Om**3-s.eye(4))and Swap**2==s.eye(4)and modzero(Swap*Om*Swap-Om**2);Tx=s.eye(4);Tx[0,1]=u0;Tx[3,1]=v0;Ty=s.eye(4);Ty[0,1]=v0;Ty[3,1]=u0;assert Swap*Tx*Swap==Ty
central=s.diag(Bb,Bb,Cc,Bb);assert central*Tx==Tx*central and central*Swap==Swap*central and central*Om==Om*central
print('ALL_ORDINARY_ISOMORPHISMS_AND_GRADED_AUTOMORPHISMS_PASS',flush=True);assert identity_count==47
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,U projectively equivalent to <a²,ac,bc,cd,d²>.','classification':'All and only the four-parameter Ore family A(p,q,r,s) with pq-rs!=0; complete ordinary isomorphism normal forms O2(P,Q),O1(h),O0.','normal_forms':{'O2':'(p,q,r,s)=(P,Q,1,1),PQ!=1;O2(P,Q) isomorphic to O2(Pprime,Qprime) iff unordered pairs equal.','O1':'(1,h,1,0),h!=0;isomorphic iff parameters equal.','O0':'(1,1,0,0),one class.','cross_family':'No isomorphism between the three types, or between Nakayama iI and -iI.'},'graded_automorphisms':{'O2_unequal_and_O1':'Ga^2 x Gm^2','O2_equal':'(Ga^2 semidirect C2) x Gm^2','O0':'(Ga^2 semidirect S3) x Gm^2'},'full_kernel_dimension':10,'pfaffian_count':len(P),'polynomial_identity_slots':identity_count,'nonzero_polynomial_identity_count':nonzero_count,'regularity':'Explicit genuine Ore extension of a quantum polynomial algebra, with all sigma-derivation identities verified.','coverage':'xi2 or xi9 nonzero excluded by actual squares;xi2=xi9=0,xi6!=0 gives exactly the Ore family;remaining closed locus excluded by a common vc/cv relation cycle.','limitations':['Other N3 square models, square-free flags and the remaining global strata are incomplete.','Independent audit and novelty search remain pending.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: third-net Ore model completely classified')
