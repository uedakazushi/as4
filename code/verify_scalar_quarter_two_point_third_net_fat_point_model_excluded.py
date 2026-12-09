"""Exclude one N3 quadruple-point model by full kernels, identities, and degree five."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_third_net_fat_point_model_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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
rec=proof['kernel'];U=[a*a,a*c,b*c+a*d,c*d,d*d];assert list(map(s.sympify,rec['U']))==U;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(10,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,10);assert detpoly(N[:,rec['kernel_pivot']],[t])==1;minor(M,rec,[t],(1-s.I)/32,10)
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
vg=rr.from_expr(vv[6]);targets=[(vg*hh)**e for hh,e in zip(H,[1,2,2,1,1,2])]+[rr.from_expr((vv[6]**2+vv[2]*vv[9])**2)];checklift(P,targets,proof['global_witness'],rr);print('FULL_KERNEL_AND_GLOBAL_IDENTITIES_PASS',len(P),flush=True)
# Exact generator interchange. This exchanges xi2 and xi9, preserving all requirements.
G=s.zeros(4);G[0,3]=G[3,0]=G[1,1]=G[2,2]=1;G2=s.kronecker_product(G,G);rows=list(Z.T.rref()[1]);T=(Z[rows,:].inv()*(G2*Z)[rows,:]).applyfunc(s.expand);assert Z*T==G2*Z and T*T==s.eye(11)and T*phaseinv==phaseinv*T;Ct=(T*C*T.T).applyfunc(s.expand);new=[Ct[j,k]for j,k in rec['real_coordinate_indices']];assert new==[-vv[1],-vv[0],vv[9],-vv[7],vv[8],-vv[5],-vv[6],-vv[3],vv[4],vv[2]];assert(Ct-C.subs(dict(zip(vv,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(11)
# On xi2!=0 scalar normalization gives xi2=1,xi6=xi9=0.
sub={vv[2]:1,vv[6]:0,vv[9]:0};vs=[v for v in vv if v not in sub];r2,*_=ring(vs,s.QQ);P2=[r2.from_expr(v.as_expr().subs(sub).expand())for v in P];H2=[r2.from_expr(v.as_expr().subs(sub).expand())for v in H];targets=[vv[8]*v for v in [vv[4],vv[1],vv[7]-vv[8],vv[5]+vv[0]*vv[8]]];checklift(P2,list(map(r2.from_expr,targets)),proof['open_witness'],r2);checklift(P2+[r2.from_expr(vv[8])],[r2.from_expr(vv[4])*v for v in H2],proof['closed_witness'],r2)
aa=s.zeros(16,1);aa[0]=1;assert(F[:,2].subs(sub|{vv[4]:0,vv[8]:0})-2*aa).applyfunc(s.expand)==s.zeros(16,1)
# On xi8!=0, division by xi8 gives this polynomial three-parameter family.
x,y,z=s.symbols('x y z');special=dict.fromkeys(vv,0)|{vv[2]:x,vv[3]:y,vv[5]:z,vv[7]:1,vv[8]:1,vv[0]:-x*z};Fp=F.subs(special,simultaneous=True).applyfunc(s.expand);assert Fp==s.Matrix(proof['hilbert']['F']);normalized={v:v/vv[8]for v in vv};checksub={vv[1]:0,vv[4]:0,vv[6]:0,vv[9]:0,vv[2]:1,vv[7]:vv[8],vv[0]:-vv[5]/vv[8]};assert(F.subs(checksub,simultaneous=True)/vv[8]-Fp.subs({x:1/vv[8],y:vv[3]/vv[8],z:vv[5]/vv[8]},simultaneous=True)).applyfunc(s.cancel)==s.zeros(16,11)
rrr=proof['hilbert_relations'];R=s.Matrix(rrr['R']);rp=rrr['rows'];cp=rrr['cols'];assert s.expand(Fp[rp,cp].det()-(512+512*s.I))==0;assert R[rp,:]==s.eye(6)and(R*Fp[rp,:]-Fp).applyfunc(s.expand)==s.zeros(16,11)
field=GaussianField([x,y,z]);relations=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(Fp[:,j])if v!=0]for j in range(11)];dims,hreport=hilbert(relations,field,5);assert dims==[1,4,10,20,35,62]and dims==proof['hilbert']['dims'];assert s.binomial(8,3)==56;print('UNIVERSAL_DEGREE_FIVE_OBSTRUCTION_PASS',dims,flush=True)
# Remaining closed locus xi2=xi6=xi9=0. A rank-three cross-relation block forces a two-cycle.
sub={vv[j]:0 for j in[2,6,9]};vs=[v for v in vv if v not in sub];rb,*_=ring(vs,s.QQ);Cb=C.subs(sub);cols=[0,2,4,7,8];cross=[1,3,6,10];B=Cb[cross,cols];recb=proof['block'];assert B==s.Matrix(recb['B']);assert Cb[[j for j in range(11)if j not in cross],cols]==s.zeros(7,5);PB=[rb.from_expr(v.as_expr().subs(sub).expand())for v in P if s.expand(v.as_expr().subs(sub))!=0];assert PB==[rb.from_expr(s.sympify(v))for v in recb['P']];HB=[s.expand(v.as_expr().subs(sub))for v in H];assert HB==list(map(s.sympify,recb['H']))
normals=[]
for ix in combinations(range(5),3):
 nn=s.Matrix([s.expand((-1)**j*B[[k for k in range(4)if k!=j],list(ix)].det())for j in range(4)]);assert(nn.T*B[:,list(ix)]).applyfunc(s.expand)==s.zeros(1,3);normals.append(list(nn))
assert normals==[[s.sympify(v)for v in row]for row in recb['normals']];min3=sum(normals,[]);coeff=s.Matrix(recb['H_minor_coefficients']);assert(s.Matrix([min3])*coeff-s.Matrix([HB])).applyfunc(s.expand)==s.zeros(1,6)
det4=[s.expand(B[:,list(ix)].det())for ix in combinations(range(5),4)];quad=[s.expand(n[0]*n[3]+n[1]*n[2])for n in normals];powers=[1,1,1,2,1,1,1,1,1,1];targets=det4+[s.expand(v**e)for v,e in zip(quad,powers)];assert targets==list(map(s.sympify,recb['lift_targets']));checklift(PB,list(map(rb.from_expr,targets)),proof['block_witness'],rb)
# Every nonzero normal satisfying the quadratic equation admits a common vc/cv direction.
n0,n1,n2,n3=s.symbols('n0:4');normal=s.Matrix([n0,n1,n2,n3]);lam=s.Matrix([n0-s.I*n2/2,n0+s.I*n2/2,n1-s.I*n3/2,n1+s.I*n3/2]);W=(Z*phaseinv)[:,cross];ordered=[2,8,11,14];assert(lam.T*W[ordered,:]-normal.T).applyfunc(s.expand)==s.zeros(1,4);L=s.Matrix([[lam[0],lam[3]],[lam[1],lam[2]]]);assert s.expand(L.det()+s.I*(n0*n3+n1*n2))==0;print('CLOSED_LOCUS_COMMON_RELATION_TWO_CYCLE_PASS',flush=True)
assert identity_count==32
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,U projectively equivalent to <a²,ac,bc+ad,cd,d²>.','conclusion':'Every top tensor on this fixed five-quadric space is excluded, including every rank-jump boundary.','full_kernel_dimension':10,'pfaffian_count':len(P),'polynomial_identity_slots':identity_count,'nonzero_polynomial_identity_count':nonzero_count,'hilbert_obstruction':'An explicit polynomial three-parameter family has generic A5=62>56, giving A5>=62 at every specialization.','boundary_obstructions':['Actual a² relation on the xi2!=0,xi8=0 chart.','A rank-three cross-relation block has a nonzero normal on n0*n3+n1*n2=0; this forces vc and cv in R for nonzero v in span(a,d).'],'coverage':'Six global H identities force xi6=0; a squared quadratic forces xi2*xi9=0; exact a/d interchange reduces to xi2!=0 or the closed locus.','limitations':['This is one N3 square model; the remaining N3 models and global strata are incomplete.','Independent audit and novelty search remain pending.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: third-net fat-point model excluded')
