import sys,json,time,itertools
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
start=time.monotonic();x=s.Symbol('x',real=True);K=s.QQ_I.frac_field(x);cache=json.loads(Path('work/2740_curve_R_W.json').read_text());rels=[[K.from_sympy(s.sympify(co,locals={'x':x,'I':s.I}))for co in row]for row in cache['R']]
h2=x**3+x*x-x-9;tp=K.from_sympy((h2+16+s.I*h2)/(4*(x*x-1)));tm=K.from_sympy((h2+16-s.I*h2)/(4*(x*x-1)))
# Bidegree coefficient arithmetic takes place inside QQ(i)(x), not expanded Sympy expressions.
mons=[(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(0,0,0,0)];pp=[((0,0,0,0),K.one),((1,0,0,0),K.one),((0,1,0,0),K.one),((0,0,0,0),tp)];qq=[((0,0,0,0),K.one),((0,0,1,0),K.one),((0,0,0,1),K.one),((0,0,0,0),tm)];rows=[]
for k in range(6):
 row=[K.zero]*9
 for i,j in itertools.product(range(4),repeat=2):row[mons.index(tuple(a+b for a,b in zip(pp[j][0],qq[i][0])))]+=pp[j][1]*qq[i][1]*rels[4*i+j][k]
 rows.append(row)
mat=DM(rows,(6,9),K);null=mat.extract(range(6),range(4)).transpose().nullspace();print('BILINEAR_NULL',null.shape,time.monotonic()-start,flush=True);assert null.shape[0]==2;lin=null*mat;assert lin.extract(range(2),range(4)).is_zero_matrix;sol=-(lin.extract(range(2),[4,6]).inv()*lin.extract(range(2),[5,7,8]));sol=sol.to_list();print('P1_Q1_SOLVED',time.monotonic()-start,flush=True)
R=K.poly_ring('ell','m');ell,m=R.gens;polyvars=[sol[0][0]*ell+sol[0][1]*m+sol[0][2],ell,sol[1][0]*ell+sol[1][1]*m+sol[1][2],m];quadrics=[]
for row in rows:
 ans=R.zero
 for mon,co in zip(mons,row):
  term=R(co)
  for var,e in zip(polyvars,mon):term*=var**e
  ans+=term
 quadrics.append(ans)
qm=[(2,0),(1,1),(0,2),(1,0),(0,1),(0,0)];MM=DM([[q.get(mon,K.zero)for mon in qm]for q in quadrics],(6,6),K);nn=MM.extract(range(6),range(3)).transpose().nullspace();LL=nn*MM;print('QUADRATIC_NULL',nn.shape,'LINEAR_RANK',LL.rank(),time.monotonic()-start,flush=True);chosen=next(row for row in LL.to_list()if row[4]);ma=-chosen[3]/chosen[4];mb=-chosen[5]/chosen[4];U=K.poly_ring('ell');ee=U.gens[0];remaining=[]
for q in quadrics:
 out=U.zero
 for(a,b),co in q.items():out+=co*ee**a*(ma*ee+mb)**b
 remaining.append(out)
G=next(q for q in remaining if q)
for q in remaining:G=G.gcd(q)
G=G.monic();assert G.degree()==2;bb=G.get((1,),K.zero);cc=G.get((0,),K.zero);disc=bb*bb-4*cc
expr=lambda c:str(s.factor(K.to_sympy(c),extension=s.I))
out={'tp':expr(tp),'tm':expr(tm),'p1_a':expr(sol[0][0]+sol[0][1]*ma),'p1_b':expr(sol[0][2]+sol[0][1]*mb),'q1_a':expr(sol[1][0]+sol[1][1]*ma),'q1_b':expr(sol[1][2]+sol[1][1]*mb),'q2_a':expr(ma),'q2_b':expr(mb),'b':expr(bb),'c':expr(cc),'disc':expr(disc),'seconds':time.monotonic()-start};Path('work/2742_curve_point_cover.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True);print('ORIGINAL_CURVE_POINT_COVER_PASS',time.monotonic()-start,flush=True)
