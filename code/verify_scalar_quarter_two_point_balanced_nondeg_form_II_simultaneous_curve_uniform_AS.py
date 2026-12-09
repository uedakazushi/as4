"""All closed curve AS4 by exact raw rank covers of a finite Koszul filtration.

Original C/R/W are freshly reconstructed. Norm-gcd covers certify ranks at
both quadratic roots, including ramified fibers; GF selects minors only.
"""
import hashlib,itertools,json,random,sys,time
from pathlib import Path
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from flint import nmod_mat
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import Matrix
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_uniform_AS'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
assert hashlib.sha256((ROOT/literal['family_input']).read_bytes()).hexdigest()==literal['family_input_sha256']
family=json.loads((ROOT/literal['family_input']).read_text());assert hashlib.sha256((ROOT/family['uniform_kernel_dependency']).read_bytes()).hexdigest()==family['uniform_kernel_dependency_sha256']
x=s.Symbol('x',real=True);y=(x*x-1)/4;u=s.Matrix([s.sympify(co,locals={'x':x})for co in family['u']]);assert u[11]==1
p,q,v,w=s.symbols('x y u w',real=True);params=[p,q,v,w];ch=next(c for c in json.loads((ROOT/family['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(t):t for t in params}).subs({p:x,q:y,v:1,w:0})for co in row]for row in ch['polynomial_kernel']]);C=s.zeros(12)
for co,(i,j)in zip(N*u,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
K=s.QQ_I.frac_field(x);CC=DM.from_Matrix(C).convert_to(K);data=CC.to_list()
@lru_cache(None)
def pf(indices):
 if not indices:return K.one
 return sum(((-1 if j%2==0 else 1)*data[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),K.zero)
P=pf(tuple(range(6)));expected=(x**3-3*x*x-x-5)*(x**3+x*x-x-9)**4/(32*(x-1)**5*(x+1)**6);assert P==K.from_sympy(expected)
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
A=CC.extract(range(6),range(6));graph=CC.extract(range(12),range(6))*A.inv();assert(CC-graph*A*graph.transpose()).is_zero_matrix
a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(t)for t in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+x*a*a+y*a*c]],*[s.I*t for t in WEDGES])).convert_to(K);relations=frame*graph;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256))
print('FRESH_ORIGINAL_CURVE_PF_AND_CYCLIC_PASS',time.monotonic()-start,flush=True)
B=GaussianMultivariateFunctionField(x);Q=K;ds=s.sympify(literal['point_square'],locals={'x':x});assert s.Poly(ds,x).eval(-1)==0 and s.Poly(ds,x).diff().eval(-1)!=0
F=NativeQuadraticFunctionField(B,B.from_sympy(ds));prime,im,em,at=literal['embedding'];assert s.isprime(prime)and(im*im+1)%prime==0
def rat(q):q=s.Rational(q);return int(q.p)*pow(int(q.q),-1,prime)%prime
def evpoly(poly):return sum(rat(s.Rational(str(co)))*pow(at,mon[0],prime)for mon,co in poly.to_dict().items())%prime
def evB(c):return(evpoly(c.real)+im*evpoly(c.imag))*pow(evpoly(c.den),-1,prime)%prime
def sample(c):return(evB(c.a)+em*evB(c.b))%prime
assert(em*em-evB(B.from_sympy(ds)))%prime==0
def fb(expr):return F(B.from_sympy(s.sympify(expr,locals={'x':x,'I':s.I})))
points=[[fb(a)+fb(b)*F.generator for a,b in p]for p in literal['points']];assert points[:2]==[[F.zero,F.zero,F.one,F.zero],[F.zero,F.one,-F.one,F.zero]];cycle=points[2:];assert len(cycle)==4
RR=[[F(B.from_fraction_field(K,co))for co in row]for row in relations.to_list()];wd=[F(B.from_fraction_field(K,co))for co in W]
for p,q in zip(cycle,cycle[1:]+cycle[:1]):assert all(not sum((q[i]*p[j]*RR[4*i+j][k]for i in range(4)for j in range(4)),F.zero)for k in range(6))
oldtable={int(i):edge for i,edge in literal['table'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:spaces[idx]=[points[j]for j in literal['spans'][str(idx)]]
def rank(rows):return nmod_mat([[sample(co)for co in row]for row in rows],prime).rank()if rows else 0
for idx,(smaller,row,target)in oldtable.items():
 p=next(p for p in spaces[idx]if rank(spaces[smaller]+[p])==len(spaces[smaller])+1)
 quotient_points.append(p);table[idx]=(smaller,len(quotient_points)-1,target)
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  co=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):co*=M[i][j]
  ans+=co
 return ans
def verify_patch(patch_rows):
 start1=time.monotonic();rows=patch_rows;M3=[[wd[4*j+k]for k in range(4)]for j in range(64)];D3mat=[M3[j]for j in rows];D3=det(D3mat);assert D3==fb((x**3+x*x-x-9)**4/(64*(x-1)**4*(x+1)**6));assert D3.norm()
 inv3=[[(-1)**(i+j)*det([[D3mat[a][b]for b in range(4)if b!=i]for a in range(4)if a!=j])/D3 for j in range(4)]for i in range(4)]
 C3=[[sum((M3[j][a]*inv3[a][k]for a in range(4)),F.zero)for k in range(4)]for j in range(64)]
 assert all(M3[j][k]==fb(s.I)*wd[64*k+j]for j in range(64)for k in range(4))
 representatives={1:[{i:F.one}for i in range(4)],2:[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:F.one,13:F.one},{11:F.one,14:F.one},{15:F.one},{5:F.one}],3:[{j:F.one}for j in rows]}
 H=[[F.zero]*16 for j in range(12)]
 for j,row in enumerate(representatives[2]):
  for word,c in row.items():H[j][word]=c
 for j,(a,b)in enumerate(itertools.combinations(range(4),2)):
  H[6+j][4*a+b]=fb(-s.I/2);H[6+j][4*b+a]=fb(s.I/2)
 ch=next(c for c in json.loads((ROOT/family['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');i,j=PAIRS[ch['compact_free_rows'][11]]
 representatives[4]={16*a+b:H[i][a]*H[j][b]for a in range(16)for b in range(16)if H[i][a]and H[j][b]}
 assert sum((c*wd[word]for word,c in representatives[4].items()),F.zero)==F.one
 coordinate_data={'representatives':{**representatives,4:[representatives[4]]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:RR,3:C3,4:[[c]for c in wd]}}
 KK=s.QQ_I.frac_field(x);base_open=(x*x-1)*(x**3-3*x*x-x-5)*(x**3+x*x-x-9);n3=B.to_fraction_field(KK,D3.norm());allowed=s.Poly(base_open*n3.numer.as_expr()*n3.denom.as_expr(),x,domain=s.QQ_I);
 for degree in range(1,5):
  width=4**(4-degree);original=Matrix([wd[j*width:(j+1)*width]for j in range(4**degree)],width,F)
  reps=coordinate_data['representatives'][degree];rank=len(reps);co=Matrix(coordinate_data['coordinates'][degree],rank,F)
  images=Matrix([[sum((a*original.data[word][j]for word,a in rep.items()),F.zero)for j in range(width)]for rep in reps],width,F)
  assert (co*images).equals(original)
  assert Matrix([[sum((a*co.data[word][j]for word,a in rep.items()),F.zero)for j in range(rank)]for rep in reps],rank,F).equals(Matrix([[F(int(i==j))for j in range(rank)]for i in range(rank)],rank,F))
 # Independence: degree 3 by D3, degree 1 by the checked cyclic transpose;
 # degree 2 by the original invertible A and L*R=1; degree 4 by representative*W=1.
 assert P and D3.norm()
 start2=time.monotonic();rng=random.Random(2669);records=[];den_checked=set()
 def mat(rows,ncols):return Matrix([list(row)for row in rows],ncols,F)
 def piv(rows,ncols):
  rows=[[sample(c)for c in row]for row in rows];rank=0;ans=[]
  for col in range(ncols):
   j=next((j for j in range(rank,len(rows))if rows[j][col]%prime),None)
   if j is None:continue
   rows[j],rows[rank]=rows[rank],rows[j];iv=pow(rows[rank][col],-1,prime);rows[rank]=[a*iv%prime for a in rows[rank]]
   for j in range(len(rows)):
    if j!=rank:
     c=rows[j][col];rows[j]=[(a-c*b)%prime for a,b in zip(rows[j],rows[rank])]
   ans.append(col);rank+=1
   if rank==len(rows):break
  return ans
 def inverse(A):
  n=A.rows;left=[list(row)for row in A.data];right=[[F(int(i==j))for j in range(n)]for i in range(n)]
  for c in range(n):
   j=next(j for j in range(c,n)if left[j][c]);left[c],left[j]=left[j],left[c];right[c],right[j]=right[j],right[c]
   v=left[c][c];left[c]=[a/v for a in left[c]];right[c]=[a/v for a in right[c]]
   for j in range(n):
    if j==c:continue
    v=left[j][c]
    if v:left[j]=[a-v*b for a,b in zip(left[j],left[c])];right[j]=[a-v*b for a,b in zip(right[j],right[c])]
  return mat(right,n)
 def residual(poly):
  p=s.Poly(poly.as_expr(),x,domain=s.QQ_I)
  while p.degree()>0:
   g=p.gcd(allowed)
   if g.degree()==0:break
   p=p.exquo(g)
  return p.monic()
 def regular(c):
  for a in [c.a,c.b]:
   key=(str(a.real),str(a.imag),str(a.den))
   if key in den_checked:continue
   co=B.to_fraction_field(KK,a);assert residual(co.denom).degree()==0,('POLE',str(co.denom))
   den_checked.add(key)
 def rankcert(M,label,uniform=True,variants=None):
  for row in M.data:
   for c in row:regular(c)
  rr=piv(M.transpose().data,M.rows);rank=len(rr)
  if not rank:
   assert M.is_zero();return 0
  BB=M.extract(rr,range(M.cols));cc=piv(BB.data,M.cols);BI=inverse(BB.extract(range(rank),cc))
  assert M.equals(M.extract(range(M.rows),cc)*BI*BB),('UPPER',label)
  if not uniform:return rank
  matrices=[M]+list(variants or [])
  for other in matrices[1:]:assert rankcert(other,(label,'variant_upper'),False)<=rank
  common=None;minors=[];seen=set()
  for turn in range(60):
   for mi,N in enumerate(matrices):
    order=list(range(N.rows))
    if turn==1:order.reverse()
    elif turn>1:rng.shuffle(order)
    chosen=piv(N.extract(order,range(N.cols)).transpose().data,N.rows)
    rowset=tuple(order[j]for j in chosen)
    if len(rowset)!=rank:continue
    BB=N.extract(rowset,range(N.cols));colset0=piv(BB.data,N.cols)
    for colset in [tuple(colset0)]+list(itertools.combinations(range(N.cols),rank)):
     key=(mi,rowset,colset)
     if key in seen:continue
     seen.add(key);square=BB.extract(range(rank),colset)
     if len(piv(square.data,rank))!=rank:continue
     dd=det(square.data);co=B.to_fraction_field(KK,dd.norm());assert co
     assert residual(co.denom).degree()==0
     pp=residual(co.numer);common=pp if common is None else common.gcd(pp)
     minors.append({'variant':mi,'rows':list(rowset),'cols':list(colset),'norm_numerator':str(co.numer.as_expr()),'norm_denominator':str(co.denom.as_expr())})
     if common.degree()==0:
      records.append({'label':label,'shape':[M.rows,M.cols],'rank':rank,'minors':minors})
      print('UNIFORM_RAW_RANK_PASS',label,M.rows,M.cols,rank,'minors',len(minors),'seconds',round(time.monotonic()-start2,2),flush=True)
      return rank
   if len(minors)>160:break
  raise AssertionError(('RANK_COVER_FAILED',label,rank,common.as_expr()if common else None))
 for point in points:
  for co in point:regular(co)
 coords={0:mat([[F.one]],1),**{d:mat(data,[1,4,6,4,1][d])for d,data in coordinate_data['coordinates'].items()}}
 reps={0:[{0:F.one}],**coordinate_data['representatives']};dims=[1,4,6,4,1]
 def multiplication(d,p):
  return mat([[sum((co*p[k]*coords[d+1].data[4*word+k][j]for word,co in rep.items()for k in range(4)),F.zero)for j in range(dims[d+1])]for rep in reps[d]],dims[d+1])
 ideals={0:{d:mat([],dims[d])for d in range(5)}};ranks={0:[0]*5}
 for idx in table:
  S=mat(spaces[idx],4);rankcert(S,('space',idx));I={0:mat([],1)};rs=[0]
  for d in range(1,5):
   I[d]=mat([row for p in S.data for row in multiplication(d-1,p).data],dims[d]);rs.append(rankcert(I[d],('ideal',idx,d)))
  ideals[idx]=I;ranks[idx]=rs
 for idx,(smaller,letter,target)in table.items():
  S=mat(spaces[idx],4);U=mat(spaces[smaller],4);p=quotient_points[letter];combined=U.vstack(mat([p],4))
  assert rankcert(combined,('quotient',idx),variants=[U.vstack(mat([p0],4))for p0 in S.data])==U.rows+1==S.rows
  assert rankcert(combined.vstack(S),('inclusion',idx),False)==S.rows
  for d in range(4):
   M=multiplication(d,p);I=ideals[smaller][d+1];J=ideals[target][d]
   stacked=I.vstack(M);rk=rankcert(stacked,('colon',idx,d),variants=[I.vstack(multiplication(d,p0))for p0 in S.data])
   assert dims[d]-rk+ranks[smaller][d+1]==ranks[target][d],('DIM',idx,d)
   assert all(rankcert(I.vstack(J*multiplication(d,p0)),('colon_inclusion',idx,d),False)==ranks[smaller][d+1]for p0 in S.data+[list(p)]),('INC',idx,d)
  assert ranks[target][4]==1
  print('UNIFORM_RAW_COLON_PASS',idx,flush=True)
 assert ranks[int(literal['full'])][1]==4

 return {'patch_rows':patch_rows,'degree3_minor_norm':str(n3),'rank_covers':records,'denominator_coefficients_checked':len(den_checked),'ideal_ranks':ranks,'seconds':time.monotonic()-start2}

patches=[verify_patch(rows)for rows in literal['degree3_minor_patches']]
allowed=s.Poly(s.sympify(literal['candidate_open'],locals={'x':x}),x,domain=s.QQ_I)
for patch in patches:
 nn=K.from_sympy(s.sympify(patch['degree3_minor_norm'],locals={'x':x,'I':s.I}))
 for poly in [nn.numer,nn.denom]:
  pp=s.Poly(poly.as_expr(),x,domain=s.QQ_I)
  while pp.degree()>0:
   gg=pp.gcd(allowed);assert gg.degree()>0;pp=pp.exquo(gg)
report={'status':'PASS_ALL_CANDIDATE_CLOSED_SIMULTANEOUS_CURVE_KOSZUL_AS4','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'candidate_open':literal['candidate_open'],'point_square':literal['point_square'],'original_border_Pfaffians':15,'original_cyclic_coefficients':256,'apolar_dimensions':[1,4,6,4,1],'finite_nonzero_ideals':11,'patches':patches,'ramification_handled':'No inversion of point discriminant. All rank bounds are exact regular raw matrices and norm-gcd minors. Surjective finite quadratic cover includes h=0 branch fibers.','AS_inference':'Each closed apolar fiber has full finite left Koszul filtration, so is quadratic Koszul Frobenius. Its quadratic dual is exactly the original six-relation algebra, hence Koszul AS4 and H=(1-t)^(-4).','full_isomorphisms':'F_x~F_xprime iff xprime=x; Aut_gr=Gm, by previously proved full projection normalizer.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Only r=-1 curve; all-closed AS surface and full simultaneous candidate coverage remain open.','Global classification, independent audit and novelty research remain open.'],'seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,separators=(',',':'))+'\n');print('PASS_ALL_CLOSED_SIMULTANEOUS_CURVE_KOSZUL_AS4',time.monotonic()-start,flush=True)
