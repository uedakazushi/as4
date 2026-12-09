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
mat=DM(rows,(6,9),K);null=mat.extract(range(6),range(4)).transpose().nullspace();print('BILINEAR_NULL',null.shape,time.monotonic()-start,flush=True);lin=null*mat;assert lin.extract(range(null.shape[0]),range(4)).is_zero_matrix
LL,piv=lin.extract(range(null.shape[0]),[4,6,7,5,8]).rref();print('LINEAR_PIVOTS',piv,time.monotonic()-start,flush=True);assert piv==(0,1,2)
reduced=LL.to_list();aa=[-reduced[j][3]for j in range(3)];bb0=[-reduced[j][4]for j in range(3)]
U=K.poly_ring('ell');ee=U.gens[0];polyvars=[aa[0]*ee+bb0[0],ee,aa[1]*ee+bb0[1],aa[2]*ee+bb0[2]];remaining=[]
for row in rows:
 out=U.zero
 for mon,co in zip(mons,row):
  term=U(co)
  for var,e in zip(polyvars,mon):term*=var**e
  out+=term
 remaining.append(out)
G=next(q for q in remaining if q)
for q in remaining:G=G.gcd(q)
G=G.monic();assert G.degree()==2;bb=G.get((1,),K.zero);cc=G.get((0,),K.zero);disc=bb*bb-4*cc
expr=lambda c:str(s.factor(K.to_sympy(c),extension=s.I))
out={'tp':expr(tp),'tm':expr(tm),'p1_a':expr(aa[0]),'p1_b':expr(bb0[0]),'q1_a':expr(aa[1]),'q1_b':expr(bb0[1]),'q2_a':expr(aa[2]),'q2_b':expr(bb0[2]),'b':expr(bb),'c':expr(cc),'disc':expr(disc),'seconds':time.monotonic()-start};Path('work/2743_curve_point_cover.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True);print('ORIGINAL_CURVE_POINT_COVER_PASS',time.monotonic()-start,flush=True)
