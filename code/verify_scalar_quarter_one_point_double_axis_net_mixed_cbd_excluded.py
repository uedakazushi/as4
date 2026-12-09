"""Exact all-parameter exclusion for scalar quarter one point double axis net mixed cbd excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_double_axis_net_mixed_cbd_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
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





modeldata=[]
def CBD(t,u,v,x,y):return[a*c,a*(b+d),c*c+t*a*a+u*a*b,d*d+v*a*a,b*c+x*a*a+y*a*b]
def add(name,p):modeldata.append(('D0_cbd_'+name,CBD(*p),[t,x],{t:2,x:3}))
add('A',(1,1,t,x,0))
add('B',(0,1,1,x,0))
add('C',(0,1,0,1,0))
for e in range(2):add('D'+str(e),(1,0,e,0,x))
add('E',(0,0,t,1,1))
add('F',(0,0,1,0,1))
for e in range(2):add('G'+str(e),(0,0,e,1,0))
add('Ax0',(1,1,t,0,0))
add('Bx0',(0,1,1,0,0))
add('E0',(0,0,0,1,1))
add('D0zero',(1, 0, 0, 0, 0))
add('D0one',(1, 0, 0, 0, 1))
add('D0mone',(1, 0, 0, 0, -1))
add('D1zero',(1, 0, 1, 0, 0))
add('D1one',(1, 0, 1, 0, 1))
add('D1mone',(1, 0, 1, 0, -1))
add('Ax0v0',(1,1,0,0,0))

metadata={'D0_cbd_A': (1, '1', 'x**3*(256 - 256*I)'), 'D0_cbd_Ax0': (3, '1', '16*t*(t + 1)**2'), 'D0_cbd_Ax0v0': (3, '1', '-16'), 'D0_cbd_B': (1, '1', 'x**3*(256 - 256*I)'), 'D0_cbd_Bx0': (3, '1', '-16'), 'D0_cbd_C': (1, '1', '256 - 256*I'), 'D0_cbd_D0': (2, '-(x - 1)*(x + 1)', 'x*(64 + 64*I)*(x - 1)*(x + 1)'), 'D0_cbd_D0mone': (2, '1', '-128 + 128*I'), 'D0_cbd_D0one': (2, '1', '-128 + 128*I'), 'D0_cbd_D0zero': (3, '1', '-16'), 'D0_cbd_D1': (2, '-(x - 1)*(x + 1)', 'x*(64 + 64*I)*(x - 1)*(x + 1)'), 'D0_cbd_D1mone': (2, '1', '-128 + 128*I'), 'D0_cbd_D1one': (2, '1', '-128 + 128*I'), 'D0_cbd_D1zero': (3, '1', '16'), 'D0_cbd_E0': (5, '1', '-8'), 'D0_cbd_E': (5, '1', '-4*I*t**3'), 'D0_cbd_F': (5, '1', '-8'), 'D0_cbd_G0': (5, '9', '24*I'), 'D0_cbd_G1': (5, '9', '-12')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==19
hzero=[];checked=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t,x];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True)
assert len(hzero)==19 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,X,A,B,C=s.symbols('t u v w x y X A B C')
def CBD(t,u,v,x,y):return[a*c,a*(b+d),c*c+t*a*a+u*a*b,d*d+v*a*a,b*c+x*a*a+y*a*b]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
assert space([a*c,a*(b+d),c*c+t*a*a+u*a*b,d*d+v*a*a+w*a*b,b*c+x*a*a+y*a*b],CBD(t-u*w/2,u,v-w*w/4,x-y*w/2,y),{b:b-w*a/2,d:d+w*a/2})==1
assert space(CBD(t,u,v,x,y),CBD(t,u,v,x-X*t,y-X*u),{b:b+X*c})==1
space(CBD(t,u,v,x,y),CBD(A*A*t/C**2,A*B*u/C**2,A*A*v/B**2,A*A*x/(B*C),A*y/C),{a:A*a,b:B*b,c:C*c,d:B*d})
weights=[[2,0,-2],[1,1,-2],[2,-2,0],[2,-1,-1],[1,0,-1]]
for ix in [(0,1),(1,2),(1,3),(0,2),(3,4),(2,4),(2,3)]:assert s.Matrix([weights[j]for j in ix]).rank()==len(ix)
assert [s.expand(f.subs({a:1,c:0,d:-b}))for f in CBD(t,u,v,x,y)[2:]]==[t+u*b,b*b+v,x+y*b]
print('ALL_CBD_GRAPH_ACTIONS_AND_TORUS_COVER_PASS')

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D0=<c²,d²,bc>,U cap aV=<ac,a(b+d)>.','normal_model_count':9,'full_kernel_count':19,'all_H_zero_count':19,'conclusion':'Every graph coefficient and every admissible boundary is excluded.','limitations':['D0 bd flag and D1,R0,R1,higher plane dimensions remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: the mixed cbd flag of the one-point double-axis net is excluded')
