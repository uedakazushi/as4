"""Exploration over finite fields only; not a characteristic-zero proof."""
import sys,json,itertools,sympy as s
sys.path.insert(0,'code')
from exact_multivariate_hilbert import quotient
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
la,x,g,U,Km,A,B,C,J,D,R=setup();a,b,c,d=s.symbols('a b c d')
label=sys.argv[1] if len(sys.argv)>1 else 'T'
pointdata=json.load(open('work/249_point_schemes.json'))[label][0]
lex=[s.sympify(e) for e in pointdata['basis']]
BP=-lex[0].subs(b,0);CP=-lex[1].subs(c,0);DP=lex[2]
from flint import nmod_poly
coefficients=[]
for expression in [BP,CP,DP]:
 row=[]
 for value in s.Poly(expression,d).all_coeffs():
  real,imag=s.expand(value).as_real_imag();row.append((int(real.p),int(real.q),int(imag.p),int(imag.q)))
 coefficients.append(row)
candidates=[]
for prime in list(s.primerange(101,20000)):
 if prime%4!=1:continue
 ii=int(s.sqrt_mod(-1,prime))
 try:
  pp=[[(an*pow(ad,-1,prime)+ii*bn*pow(bd,-1,prime))%prime for an,ad,bn,bd in row] for row in coefficients]
 except ValueError:continue
 factors=nmod_poly(list(reversed(pp[2])),prime).factor()[1]
 roots=sorted((-int(f[0])*pow(int(f[1]),-1,prime))%prime for f,m in factors if f.degree()==1)
 candidates.append((len(roots),prime,ii,pp,roots))
 if len(roots)==13:break
_,prime,ii,pp,roots=max(candidates,key=lambda r:r[0]);p=prime
print('FIELD',label,p,'i',ii,'noncoordinate',len(roots)-1,flush=True)
def ev(cs,v):
 out=0
 for co in cs:out=(out*v+co)%p
 return out
points=[(1,ev(pp[0],z),ev(pp[1],z),z) for z in roots]+[(0,1,0,0),(0,0,1,0),(0,0,0,1)]
K=s.GF(p)
def scalar(v):
 v=s.cancel(v.subs(s.I,ii));nn,dd=v.as_numer_denom();return int(nn)*pow(int(dd),-1,p)%p
values=normals(la,x,g,1) if label=='T' else normal(la,s.Integer(2),x,g,1)
RR=R.subs(values,simultaneous=True).subs(la,2).applyfunc(s.cancel)
rows={j:{i:K(scalar(RR[i,j])) for i in range(16) if scalar(RR[i,j])} for j in range(6)}
coord,free,piv=quotient(rows,16,K)
rels=[[(i//4,i%4,coord[i].get(j,K.zero)) for i in range(16) if coord[i].get(j,K.zero)] for j in range(10)]
dims=[1,4];hist={1:{i:{i:K.one} for i in range(4)}};words={0:[()],1:[(i,) for i in range(4)]}
for n in range(2,6):
 data={}
 for pre in range(dims[n-2]):
  for ell,rel in enumerate(rels):
   row={}
   for i,j,co in rel:
    for k,v in hist[n-1].get(4*pre+i,{}).items():row[4*k+j]=row.get(4*k+j,K.zero)+co*v
   row={j:v for j,v in row.items() if v}
   if row:data[len(rels)*pre+ell]=row
 cc,ff,_=quotient(data,4*dims[n-1],K);hist[n]=cc;dims.append(len(ff));words[n]=[words[n-1][j//4]+(j%4,) for j in ff]
assert dims==[1,4,6,4,1,0],dims

def evaluate(word):
 out={0:K.one}
 for n,i in enumerate(word,1):
  new={}
  for j,co in out.items():
   for k,v in hist[n].get(4*j+i,{}).items():new[k]=new.get(k,K.zero)+co*v
  out={j:v for j,v in new.items() if v}
 return tuple(int(out.get(j,K.zero)) for j in range(dims[len(word)]))
tables={n:[[evaluate((i,)+w) for w in words[n-1]] for i in range(4)] for n in range(1,5)}
def span(rows,n=4):
 data=[list(row) for row in rows if any(row)];r=0
 for col in range(n):
  inds=[i for i in range(r,len(data)) if data[i][col]%p]
  if not inds:continue
  ii=inds[0];data[ii],data[r]=data[r],data[ii];iv=pow(data[r][col],-1,p);data[r]=[(x*iv)%p for x in data[r]]
  for i in range(len(data)):
   if i!=r and data[i][col]:
    co=data[i][col];data[i]=[(u-co*v)%p for u,v in zip(data[i],data[r])]
  r+=1
  if r==len(data):break
 return tuple(tuple(row) for row in data[:r])
def remainder(row,basis):
 row=list(row)
 for rr in basis:
  piv=next(i for i,v in enumerate(rr) if v);co=row[piv]
  if co:row=[(u-co*v)%p for u,v in zip(row,rr)]
 return tuple(row)
def kernel(rows,n):
 rr=span(rows,n);piv=[next(i for i,v in enumerate(row) if v) for row in rr];free=[j for j in range(n) if j not in piv];out=[]
 for j in free:
  v=[0]*n;v[j]=1
  for row,i in zip(rr,piv):v[i]=-row[j]%p
  out.append(tuple(v))
 return span(out,n)
ideals={}
def ideal(L):
 if L in ideals:return ideals[L]
 result=[()]
 for n in range(1,5):
  rows=[]
  for v in L:
   for j in range(dims[n-1]):rows.append(tuple(sum(v[i]*tables[n][i][j][k] for i in range(4))%p for k in range(dims[n])))
  result.append(span(rows,dims[n]))
 result.append(());ideals[L]=result;return result
family={()}
for r in range(1,4):
 family.update(span(t) for t in itertools.combinations(points,r))
full=span([(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]);family.add(full)

# Add every rational line-module plane through every rational point line.
Y,Z,T=s.symbols('Y Z T')
def univariate_roots(expressions,var):
 polys=[]
 for expr in expressions:
  pol=s.Poly(expr,var,modulus=p)
  if pol.is_zero:continue
  polys.append(nmod_poly([int(co)%p for co in reversed(pol.all_coeffs())],p))
 if not polys:return None
 common=polys[0]
 for pol in polys[1:]:common=common.gcd(pol)
 return sorted((-int(q[0])*pow(int(q[1]),-1,p))%p for q,m in common.factor()[1] if q.degree()==1)
line_planes=set();positive_charts=[]
for point_index,u in enumerate(points):
 Uline=span([u]);Uideal=ideal(Uline);pivot=next(j for j,v in enumerate(u) if v)
 variable_indices=[j for j in range(4) if j!=pivot]
 basis=Uideal[2];pivots=[next(j for j,v in enumerate(row) if v) for row in basis];free2=[j for j in range(6) if j not in pivots]
 assert len(free2)==3
 matrix=[]
 for j in range(4):
  data=[remainder(tables[2][i][j],basis) for i in variable_indices]
  matrix.append([sum(v*row[k] for v,row in zip([Y,Z,T],data)) for k in free2])
 matrix=s.Matrix(matrix)
 minors=[s.Poly(matrix[list(indices),:].det(),Y,Z,T,modulus=p).as_expr() for indices in itertools.combinations(range(4),3)]
 equations=[e.subs(T,1) for e in minors];G=s.groebner(equations,Y,Z,modulus=p,order='lex')
 if list(G)==[s.S.One]:directions=[]
 elif not G.is_zero_dimensional:
  positive_charts.append(point_index);directions=[]
 else:
  zs=univariate_roots([e for e in G if not e.has(Y)],Z);assert zs is not None
  directions=[]
  for zv in zs:
   ys=univariate_roots([e.subs(Z,zv) for e in G],Y);assert ys is not None
   directions.extend((yv,zv,1) for yv in ys)
 ys=univariate_roots([e.subs({Z:1,T:0}) for e in minors],Y)
 if ys is None:positive_charts.append(point_index)
 else:directions.extend((yv,1,0) for yv in ys)
 if all(int(e.subs({Y:1,Z:0,T:0}))%p==0 for e in minors):directions.append((1,0,0))
 for direction in directions:
  v=[0]*4
  for j,value in zip(variable_indices,direction):v[j]=value
  plane=span([u,v]);assert len(plane)==2 and len(ideal(plane)[2])<=5
  line_planes.add(plane)
 print('POINT_LINES',point_index,len(directions),flush=True)
family.update(line_planes)
for plane in line_planes:
 for point in points:family.add(span([*plane,point]))
print('LINE_PLANES',len(line_planes),'POSITIVE_CHARTS',positive_charts,flush=True)
print('INITIAL_FAMILY',len(family),flush=True)
choices={};new=set()
for I in list(family):
 if not I:continue
 choices[I]=[];Id=ideal(I)
 for JJ in [v for v in family if len(v)==len(I)-1]:
  if any(any(remainder(v,I)) for v in JJ):continue
  v=next(v for v in I if any(remainder(v,JJ)));Jd=ideal(JJ)
  target=[dims[n]-len(Id[n+1])+len(Jd[n+1]) for n in range(5)]
  vals=[remainder(tuple(sum(v[i]*tables[2][i][j][k] for i in range(4))%p for k in range(6)),Jd[2]) for j in range(4)]
  KK=kernel(list(zip(*vals)),4)
  if len(KK)!=target[1]:raise AssertionError('colon rank')
  if [len(row) for row in ideal(KK)[:5]]!=target:continue
  if KK not in family:new.add(KK);continue
  choices[I].append((JJ,KK,v))
print('COLON_OUTSIDE',len(new),'WITH_EDGES',sum(bool(v) for v in choices.values()),flush=True)
active=set(family)
while True:
 gone={I for I in active if I and not any(J in active and KK in active for J,KK,v in choices[I])}
 if not gone:break
 active-=gone
print('ACTIVE',len(active),'FULL',full in active,flush=True)
report={'field':p,'i':ii,'label':label,'scope':'finite-field exploration only','points':points,'family_size':len(family),'active_size':len(active),'full_ideal_active':full in active,'outside_colons':list(new)}
if full in active:
 selected={};todo=[full]
 while todo:
  I=todo.pop()
  if not I or I in selected:continue
  edge=next((J,KK,v) for J,KK,v in choices[I] if J in active and KK in active);selected[I]=edge;todo.extend(edge[:2])
 report['selected_edges']=[{'I':I,'J':J,'K':KK,'v':v} for I,(J,KK,v) in selected.items()]
 print('SELECTED',len(selected),flush=True)
json.dump(report,open('work/250_'+label+'_finite_filtration.json','w'),indent=2)
