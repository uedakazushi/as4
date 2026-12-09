import sys,json,time,itertools
from pathlib import Path
import sympy as s
sys.path.insert(0,'code')
src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS.py').read_text();src=src[:src.index("print('PASS_ALL_ORIGINAL_SURFACE")];src=src.replace("ROOT=Path(__file__).resolve().parents[1]","ROOT=Path.cwd()");exec(compile(src,'<surface_original>','exec'),globals())
print('SURFACE_ORIGINAL_POLYNOMIALS_READY',time.monotonic()-start,flush=True)
# Form the normalized original relation graph by polynomial multiplication before cancellation.
graph=[[B.one if i==j else B.zero for j in range(6)]for i in range(6)]
for i in range(6,12):graph.append([pb(sum((C[i][k]*cofactor[k][j]for k in range(6)),ctx.constant(0)))/pb(Pscaled)for j in range(6)])
RR=(frame*Matrix(graph,6,B)).data;W=[co/pb(DP)for co in W];print('SURFACE_NORMALIZED_R_W_READY',time.monotonic()-start,flush=True)
# Degree1 vector p=(1,p1,p2,tp), q=(1,q1,q2,tm).
h2=(x+r)*(x-r)**2-8;tp=B.from_sympy((h2+16+s.I*h2)/(4*(x*x-r*r)));tm=B.from_sympy((h2+16-s.I*h2)/(4*(x*x-r*r)))
mons=[(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(0,0,0,0)];pp=[((0,0,0,0),B.one),((1,0,0,0),B.one),((0,1,0,0),B.one),((0,0,0,0),tp)];qq=[((0,0,0,0),B.one),((0,0,1,0),B.one),((0,0,0,1),B.one),((0,0,0,0),tm)];rows=[]
for k in range(6):
 row=[B.zero]*9
 for i,j in itertools.product(range(4),repeat=2):row[mons.index(tuple(a+b for a,b in zip(pp[j][0],qq[i][0])))]+=pp[j][1]*qq[i][1]*RR[4*i+j][k]
 rows.append(row)
def rref(rows,columns):
 rows=[list(row)for row in rows];rank=0;piv=[]
 for col in columns:
  choice=next((j for j in range(rank,len(rows))if rows[j][col]),None)
  if choice is None:continue
  rows[rank],rows[choice]=rows[choice],rows[rank];v=rows[rank][col];rows[rank]=[co/v for co in rows[rank]]
  for j in range(len(rows)):
   if j!=rank:
    co=rows[j][col]
    if co:rows[j]=[a-co*b for a,b in zip(rows[j],rows[rank])]
  piv.append(col);rank+=1
  if rank==len(rows):break
 return rows,piv
reduced,piv=rref(rows,range(4));assert len(piv)==2;linear=reduced[2:];assert all(not co for row in linear for co in row[:4]);LL,piv=rref([[row[j]for j in [4,6,7,5,8]]for row in linear],range(5));print('SURFACE_LINEAR_PIVOTS',piv,time.monotonic()-start,flush=True);assert piv==[0,1,2];aa=[-LL[j][3]for j in range(3)];bb=[-LL[j][4]for j in range(3)]
# Polynomial arithmetic in ell with QQ(i)(x,r) coefficients.
def mul(a,b):
 out=[B.zero]*(len(a)+len(b)-1)
 for i,co in enumerate(a):
  for j,cc in enumerate(b):out[i+j]+=co*cc
 return out
polys=[];variables=[[bb[0],aa[0]],[B.zero,B.one],[bb[1],aa[1]],[bb[2],aa[2]]]
for row in rows:
 out=[B.zero]*3
 for mon,co in zip(mons,row):
  term=[co]
  for var,e in zip(variables,mon):
   for _ in range(e):term=mul(term,var)
  for i,co in enumerate(term):out[i]+=co
 polys.append(out)
gg=next(row for row in polys if row[2]);quad=[co/gg[2]for co in gg];assert all(all(not(row[j]-row[2]*quad[j])for j in range(3))for row in polys);disc=quad[1]*quad[1]-4*quad[0]
print('SURFACE_ORIGINAL_POINT_QUADRATIC_IDENTITIES_PASS',time.monotonic()-start,flush=True)
ser=lambda co:str(s.factor(B.to_sympy(co),extension=s.I))
out={'tp':ser(tp),'tm':ser(tm),'p1_a':ser(aa[0]),'p1_b':ser(bb[0]),'q1_a':ser(aa[1]),'q1_b':ser(bb[1]),'q2_a':ser(aa[2]),'q2_b':ser(bb[2]),'b':ser(quad[1]),'c':ser(quad[0]),'disc':ser(disc),'seconds':time.monotonic()-start};Path('work/2752_surface_point_cover.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
Path('work/2752_surface_R_W.json').write_text(json.dumps({'R':[[str(B.to_sympy(co))for co in row]for row in RR],'W':[str(B.to_sympy(co))for co in W]},separators=(',',':'))+'\n');print('SURFACE_POINT_COVER_AND_ORIGINAL_CACHE_PASS',time.monotonic()-start,flush=True)
