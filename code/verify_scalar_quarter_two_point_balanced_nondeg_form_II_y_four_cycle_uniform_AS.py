"""Exact uniform apolar Koszul filtration on the stated closed-parameter open.

Norm-gcd covers certify ranks over both components of every quadratic fiber.
Finite-field arithmetic selects minors only; all identities are exact.
"""
import gzip,hashlib,itertools,json,random,sys,time
from functools import lru_cache
from pathlib import Path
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
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_y_four_cycle_uniform_AS'
start=time.monotonic();literal=json.loads((ROOT/'research_inputs'/(SLUG+'.json')).read_text())
assert hashlib.sha256((ROOT/literal['family_input']).read_bytes()).hexdigest()==literal['family_input_sha256']
family=json.loads((ROOT/literal['family_input']).read_text())
assert hashlib.sha256((ROOT/family['uniform_kernel_dependency']).read_bytes()).hexdigest()==family['uniform_kernel_dependency_sha256']
r = s.Symbol('r', real=True)
K = s.QQ_I.frac_field(r)
uu = s.Matrix([s.sympify(co, locals={'r': r}) for co in family['u']])
assert uu[11] == 1
x, y, u, w = s.symbols('x y u w', real=True)
params = [x, y, u, w]
ch = next(c for c in json.loads((ROOT/family['uniform_kernel_dependency']).read_text())['charts'] if c['chart'] == 'v_one')
N = s.Matrix([[s.sympify(co, locals={str(p): p for p in params}).subs(
    {x: 0, y: -r*r/4, u: 1, w: 0}) for co in row] for row in ch['polynomial_kernel']])
C = s.zeros(12)
for co, (j, k) in zip(N*uu, PAIRS):
    C[j, k] = s.cancel(co)
    C[k, j] = -C[j, k]
CC = DM.from_Matrix(C).convert_to(K)
values = CC.to_list()
@lru_cache(None)
def pf(indices):
    if not indices:
        return K.one
    return sum(((-1 if j % 2 == 0 else 1)*values[indices[0]][indices[j]]*
                pf(indices[1:j]+indices[j+1:]) for j in range(1, len(indices))), K.zero)
P = pf(tuple(range(6)))
expected = -(r**3-8)**4*(3*r**3+8)/(32*r**9)
assert P == K.from_sympy(expected)
for i, j in itertools.combinations(range(6, 12), 2):
    assert not pf(tuple(range(6))+(i, j))
A = CC.extract(range(6), range(6))
TG = CC.extract(range(12), range(6))*A.inv()
assert (CC-TG*A*TG.transpose()).is_zero_matrix
a, b, c, d = Y
frame = DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q) for q in
    [a*b, a*d, b*d-a*a, c*d, d*d-a*c, b*b+b*c-r*r*a*c/4]],
    *[s.I*q for q in WEDGES])).convert_to(K)
relations = frame*TG
WW = frame*CC*frame.transpose()
W = [co for row in WW.to_list() for co in row]
ii = K.convert(s.I)
assert all(W[RIGHT[j]]+ii*W[j] == K.zero for j in range(256))
candidate=s.Poly(s.sympify(literal['candidate_open'],locals={'r':r}),r,domain=s.QQ_I)
for row in relations.to_list():
 for co in row:
  den=s.Poly(co.denom.as_expr(),r,domain=s.QQ_I)
  while den.degree()>0:
   common=den.gcd(candidate);assert common.degree()>0;den=den.exquo(common)
# Exact connection to the independently certified closed AS fiber and its entire mu3 orbit.
assert hashlib.sha256((ROOT/family['closed_AS_input']).read_bytes()).hexdigest()==family['closed_AS_input_sha256']
closed=json.loads(gzip.decompress((ROOT/family['closed_AS_input']).read_bytes()))
assert uu.subs(r,-2)==s.Matrix([s.sympify(c)for c in closed['compact_u']])
assert [s.expand(K.to_sympy(c).subs(r,-2))for c in W]==[s.sympify(c)for c in closed['original_W_sample']]
zeta=s.Symbol('zeta');characters=[0,2,1,0,2,1,1,0,2,0,2,1]
for j,co in enumerate(uu):
 num,den=s.together(co.subs(r,zeta*zeta*r)-zeta**(characters[j]-1)*co).as_numer_denom()
 assert s.rem(s.Poly(num,zeta),s.Poly(zeta**3-1,zeta)).is_zero
 assert len(s.Poly(den,r,zeta).terms())==1
start0=time.monotonic();B=GaussianMultivariateFunctionField(r);F=NativeQuadraticFunctionField(B,B.from_sympy(s.sympify(literal['quadratic_square'],locals={'r':r})))
def fb(expr):return F(B.from_sympy(expr))
def point_expr(key):return s.sympify(literal['point'][key],locals={'r':r,'I':s.I})
t=fb(point_expr('t'))
ell=fb(point_expr('ell_base'))+fb(point_expr('ell_h'))*F.generator
q1=fb(point_expr('q1_unsimplified_base'))+fb(point_expr('q1_ell_multiplier'))*ell
P0=[F.one,q1,ell,t]
prime,at,im,em=literal['pivot_sample']
def evB(co):
 def ev(p):return sum(int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(at,int(mon[0]),prime)for mon,c in p.to_dict().items())%prime
 d=ev(co.den);assert d;return(ev(co.real)+im*ev(co.imag))*pow(d,-1,prime)%prime
assert (em*em-evB(F.square))%prime==0
assert (im*im+1)%prime==0
def sample(co):return(evB(co.a)+em*evB(co.b))%prime
assert [sample(c)for c in P0]==[1,327,834,961]
RR=[[F(B.from_fraction_field(K,co))for co in row]for row in relations.to_list()]
edge_norms=[]
def det(M):
 n=len(M);ans=F.zero
 for p in itertools.permutations(range(n)):
  term=F((-1)**sum(p[i]>p[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(p):term*=M[i][j]
  ans+=term
 return ans
def successor(point):
 M=[[sum((point[j]*RR[4*i+j][k]for j in range(4)),F.zero)for k in range(6)]for i in range(4)]
 E,rank=nmod_mat([[sample(c)for c in row]for row in M[1:]],prime).rref();assert rank==3
 cols=[next(j for j in range(6)if E[i,j])for i in range(3)]
 A=[[M[i][j]for j in cols]for i in range(1,4)];D=det(A);assert D.norm();edge_norms.append(D.norm())
 inverse=[[(-1)**(i+j)*det([[A[a][b]for b in range(3)if b!=i]for a in range(3)if a!=j])/D for j in range(3)]for i in range(3)]
 answer=[F.one]+[-sum((M[0][cols[a]]*inverse[a][i]for a in range(3)),F.zero)for i in range(3)]
 assert all(not sum((answer[i]*M[i][k]for i in range(4)),F.zero)for k in range(6))
 return answer
cycle=[P0]
for i in range(3):
 cycle.append(successor(cycle[-1]));print('EXACT_QUADRATIC_FOUR_CYCLE_EDGE',i,[sample(c)for c in cycle[-1]],time.monotonic()-start0,flush=True)
assert successor(cycle[-1])==P0
assert len({tuple(map(sample,p))for p in cycle})==4
points=[[F.zero,F.zero,F.one,F.zero],[F.zero,F.one,-F.one,F.zero],cycle[3],cycle[0],cycle[1],cycle[2]]
space_norms=[]
def rowbasis(rows):
 rows=[list(row)for row in rows];pivot=0
 for j in range(4):
  choice=next((i for i in range(pivot,len(rows))if sample(rows[i][j])),None)
  if choice is None:continue
  rows[pivot],rows[choice]=rows[choice],rows[pivot];v=rows[pivot][j];assert v.norm();space_norms.append(v.norm());rows[pivot]=[c/v for c in rows[pivot]]
  for i in range(len(rows)):
   if i==pivot:continue
   c=rows[i][j]
   if c:rows[i]=[a-c*b for a,b in zip(rows[i],rows[pivot])]
  pivot+=1
 assert all(not c for row in rows[pivot:]for c in row)
 return rows[:pivot]
oldtable={int(i):edge for i,edge in literal['filtration'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:
 spaces[idx]=rowbasis([points[j]for j in literal['spaces'][str(idx)]])
for idx,(smaller,row,target)in oldtable.items():quotient_points.append(spaces[idx][row]);table[idx]=(smaller,len(quotient_points)-1,target)
print('EXACT_QUADRATIC_POINTS_AND_SPACES_PASS',len(spaces),time.monotonic()-start0,flush=True)
wd=[F(B.from_fraction_field(K,c))for c in W]

def verify_patch(patch_rows):
 start1=time.monotonic();rows=patch_rows;M3=[[wd[4*j+k]for k in range(4)]for j in range(64)];D3mat=[M3[j]for j in rows];D3=det(D3mat);assert D3==fb((r**3-8)**4/(64*r**10));assert D3.norm()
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
 KK=s.QQ_I.frac_field(r);base_open=r*(r**3-8)*(r**3+8)*(3*r**3+8);n3=B.to_fraction_field(KK,D3.norm());allowed=s.Poly(base_open*n3.numer.as_expr()*n3.denom.as_expr(),r,domain=s.QQ_I);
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
  p=s.Poly(poly.as_expr(),r,domain=s.QQ_I)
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
base_poly=s.Poly(s.sympify(literal['base_open'],locals={'r':r}),r,domain=s.QQ_I)
cover=None
for patch in patches:
 co=s.QQ_I.frac_field(r).from_sympy(s.sympify(patch['degree3_minor_norm'],locals={'r':r}))
 pp=s.Poly(co.numer.as_expr(),r,domain=s.QQ_I)
 while pp.degree()>0:
  common=pp.gcd(base_poly)
  if not common.degree():break
  pp=pp.exquo(common)
 cover=pp if cover is None else cover.gcd(pp)
assert cover.degree()==0,'Coordinate patches do not cover the claimed open'
report={'status':'PASS_ALL_CANDIDATE_CLOSED_AS4_BY_UNIFORM_FILTRATION_AND_CLOSED_ORBIT','candidate_open':literal['candidate_open'],'uniform_filtration_open':literal['base_open'],'quadratic_square':literal['quadratic_square'],'input_sha256':hashlib.sha256((ROOT/'research_inputs'/(SLUG+'.json')).read_bytes()).hexdigest(),'coordinate_patches':patches,'all_closed_rank_cover_residual_gcd':str(cover.monic().as_expr()),'apolar_dimensions':[1,4,6,4,1],'filtration_ideals':11,'AS_inference':'All closed apolar fibers have the verified finite left Koszul filtration, hence are quadratic Koszul Frobenius. Their quadratic dual is the original six-relation algebra, so that algebra is Koszul AS4 with H=(1-t)^(-4).','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['The uniform eleven-ideal filtration is asserted only on r³!=−8; the separately certified r=-2 nine-ideal proof and exact mu3 covariance cover the remaining orbit.','No complete coverage of all candidates or global classification.'],'seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,separators=(',',':'))+'\n')
print('PASS_ALL_CANDIDATE_CLOSED_EXTRA_FAMILY_AS4',len(patches),time.monotonic()-start,flush=True)
