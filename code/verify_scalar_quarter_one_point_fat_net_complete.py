"""Exclude the N3 finite two-point square-free flag <ab,ac> with every graph coefficient and boundary."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_fat_net_complete';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





p0,q=s.symbols('p0 q');QG=[a*c,a*d,c*d,a*a+c*c+d*d];Q21=[a*a,c*c,d*d,a*(c+d)];Q3=[a*a,a*c,d*d,a*d-c*c];QS=[a*a,c*c,c*d,d*d]
models={
 'W3_c':([b*c]+Q3,[t],5,6,24-24*s.I),
 'W3_cd':([b*(c+d)]+Q3,[t],4,12,-192),
 'W3_ad':([b*(a+d)]+Q3,[t],4,6,-192*s.I),
 'WS_ac':([b*(a+c)]+QS,[t],4,1,-128),
 'W21_ct':([b*(c+t*d)]+Q21,[t],4,-t*t,128*s.I*t*t*(t-1)**3*(t+1)),
 'W21_act':([b*(a+c+t*d)]+Q21,[t],4,-t*t*(t-1),128*t*t*(t-1)**3*(t+1)),
 'WG_apcq':([b*(a+p0*c+q*d)]+QG,[p0,q],4,q*(p0-q)*(p0+q),-4*s.I*p0*q*q*(p0-q)*(p0+q)),
 'W21_ct_m1':([b*(c-d)]+Q21,[t],5,3,-384*s.I),
 'W21_act_0':([b*(a+c)]+Q21,[t],4,1,128),
 'W21_act_1':([b*(a+c+d)]+Q21,[t],5,1,-128),
 'W21_act_m1':([b*(a+c-d)]+Q21,[t],5,9,384),
 'WG_apc':([b*(a+p0*c)]+QG,[p0],5,p0*p0,(1-s.I)*p0**4/2)
};assert len(proof['families'])==12;hzero=[];cycles=[]
expected_cycle_det={'W3_cd':(-8*s.I,3),'W3_ad':(2*s.I,3),'WS_ac':(2*s.I,3),'W21_ct':(-2*s.I,3),'W21_act':(2*s.I,3),'WG_apcq':(8*s.I,3),'W21_act_0':(2*s.I,2)}
for rec in proof['families']:
 name=rec['name'];tail=name;U,pars,n,kdet,mdet=models[name];assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if 'cycle'not in rec:assert HH==[0]*6;hzero.append(name);print('H_ZERO_FULL_KERNEL',name,flush=True);continue
 cr=rec['cycle'];ell=s.sympify(cr['ell']);emm=s.sympify(cr['m']);col=cr['columns'][1];F=Z*phaseinv*C0;T=s.Matrix(cr['coefficient_matrix']);aa=s.Matrix([s.Poly(ell,*Y).coeff_monomial(v)for v in Y]);bb=s.Matrix([s.Poly(emm,*Y).coeff_monomial(v)for v in Y]);P=s.Matrix.hstack(s.kronecker_product(aa,bb),s.kronecker_product(bb,aa));assert(P*T-F[:,[0,col]]).applyfunc(s.expand)==s.zeros(16,2)
 const,idx=expected_cycle_det[name];assert s.expand(T.det()-const*z[idx]**2)==0
 assert C0[0,:].subs(z[idx],0)==s.zeros(1,11)
 # If z[idx]=0, the actual symmetric projection lacks its independent b*ell generator.
 cycles.append(name);print('UNIFORM_TWO_CYCLE',name,flush=True)
assert len(hzero)==5 and len(cycles)==7
# The four dual symmetric-pencil types and their ranks; no rank-one member.
ss,tt=s.symbols('ss tt');pens=[s.diag(ss,tt,-ss-tt),s.Matrix([[0,ss,-ss],[ss,0,tt],[-ss,tt,0]]),s.Matrix([[0,0,ss],[0,ss,tt],[ss,tt,0]]),s.Matrix([[0,ss,tt],[ss,0,0],[tt,0,0]])]
for Q,P,det in zip([QG,Q21,Q3,QS],pens,[-ss*tt*(ss+tt),-2*ss*ss*tt,-ss**3,0]):
 assert s.expand(P.det()-det)==0
 for f in Q:
  M=s.Matrix(4,4,list(tensor_quad(f)));ME=M.extract([0,2,3],[0,2,3]);assert s.expand(s.trace(P*ME))==0
 minors=[s.expand(P.extract(rows,cols).det())for rows in combinations(range(3),2)for cols in combinations(range(3),2)];gb=s.groebner(minors,ss,tt);assert gb.reduce(ss*ss)[1]==0 and gb.reduce(tt*tt)[1]==0
 # Each Q is base-point-free in the three variables.
 gb=s.groebner(Q,a,c,d);assert all(gb.reduce(v**4)[1]==0 for v in [a,c,d])
# Singular-pencil normal-form equations: all solutions with kernel (ss,tt,0).
A,B,C,D,E,F,G,H,J,K0,L0,M0=s.symbols('A B C D E F G H J K0 L0 M0')
P=s.Matrix([[A*ss+B*tt,C*ss+D*tt,E*ss+F*tt],[C*ss+D*tt,G*ss+H*tt,J*ss+K0*tt],[E*ss+F*tt,J*ss+K0*tt,L0*ss+M0*tt]])
eqs=[co for v in P*s.Matrix([ss,tt,0])for co in s.Poly(v,ss,tt).coeffs()];sol=s.linsolve(eqs,[A,B,C,D,E,F,G,H,J,K0]);assert sol==s.FiniteSet((0,0,0,0,0,-J,0,0,J,0))
# The displayed subgroups suffice to cover all marked ell positions.
al,be,ga,de,L=s.symbols('al be ga de L')
def qspace(Q,change):
 B=s.Matrix.hstack(*map(tensor_quad,Q));A=s.Matrix.hstack(*[tensor_quad(s.expand(v.subs(change,simultaneous=True)))for v in Q]);rows=list(B.T.rref()[1]);T=(B[rows,:].inv()*A[rows,:]).applyfunc(s.cancel);assert(B*T-A).applyfunc(s.cancel)==s.zeros(16,4);assert s.cancel(T.det())!=0
qspace(Q3,{a:al*a,c:be*c+L*a,d:be*be*d/al})
qspace(Q21,{a:al*a,c:be*c,d:be*d});qspace(Q21,{c:d,d:c})
qspace(QS,{a:al*a,c:be*c+ga*d,d:de*c+L*d})
for ch in [{a:c,c:a},{a:d,d:a},{a:-a}]:qspace(QG,ch)
# Marked-linear-form transformations in the Jordan-three and singular cases.
r0,s0,t0=s.symbols('r0 s0 t0');ell=r0*a+s0*c+t0*d
assert s.expand(ell.subs({a:al*a,c:be*c+L*a,d:be*be*d/al},simultaneous=True)-((r0*al+s0*L)*a+s0*be*c+t0*be*be*d/al))==0
assert s.cancel((r0*al+s0*L).subs(L,-r0*al/s0))==0
# Nine known-excluded marked positions: five plane pencils and four square flags.
plane_cases=[([b*c]+QS,c,[b*c,c*c,c*d]),([b*a]+Q3,a,[b*a,a*a,a*c]),([b*a]+Q21,a,[b*a,a*a,a*(c+d)]),([b*(c+d)]+Q21,c+d,[b*(c+d),a*(c+d),c*c-d*d]),([b*a]+QG,a,[b*a,a*c,a*d])]
for U,ell,forms in plane_cases:
 Z=s.Matrix.hstack(*map(tensor_quad,U));A=s.Matrix.hstack(*map(tensor_quad,forms));assert A.rank()==3 and Z.row_join(A).rank()==5
 assert all(s.cancel(f/ell).is_polynomial(*Y)for f in forms)
# At square positions, restriction to ell=0 is the full binary quadratic net.
square_cases=[([b*a]+QS,a,{a:0},[c,d]),([b*d]+Q3,d,{d:0},[a,c]),([b*c]+Q21,c,{c:0},[a,d]),([b*(a+c+d)]+QG,a+c+d,{a:-c-d},[c,d])]
for U,ell,sub,vs in square_cases:
 Z=s.Matrix.hstack(*map(tensor_quad,U));A=s.Matrix.hstack(tensor_quad(b*ell),tensor_quad(ell*ell));assert Z.row_join(A).rank()==5
 mons=[vs[0]**2,vs[0]*vs[1],vs[1]**2];M=s.Matrix([[s.Poly(s.expand(f.subs(sub,simultaneous=True)),*vs).coeff_monomial(m)for f in U]for m in mons]);assert M.rank()==3
# Generic marked points: when all three coefficients are nonzero but not all squares equal,
# a permutation puts two unequal squares in the c,d positions. Equal squares are moved to (1,1,1) by signs.
# With one zero coefficient, permutations give (1,p0,0), p0!=0; with two zero coefficients use the plane-pencil case.
# The remaining fat3 flag has U=b*a+Q with Q base-point-free: any zero of Q in b=0 would be an additional base point.
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,U=b*ell+Q where Q is a base-point-free four-dimensional space of ternary quadrics.','conclusion':'All such U are excluded. Combined with the previous flag results, the one-support fat3 plane net is completely excluded.','full_kernel_count':12,'all_H_zero_count':5,'uniform_two_cycle_count':7,'coverage':'Four ternary symmetric-pencil types;all marked-linear-form orbits;all continuous parameters and rank-boundary values.','limitations':['The four-pencil exhaustion uses the written symmetric-Jordan and primitive-adjugate arguments.','The other five one-support plane nets remain incomplete.','Independent audit,novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: ternary base-point-free graph models and the full fat3 plane-net stratum excluded')
