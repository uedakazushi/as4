from pathlib import Path
import sys,json,time,itertools,functools,random,traceback
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq,nmod_poly
from finite_split_fiber_product import Product
from exact_etale_matrix_inverse import division_free_inverse_rows
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
st=time.monotonic();graphs=json.load(open('work/4991_other_s_Pzero_minusdelta_graph.json'))['graphs'];typed=json.load(open('work/4981_other_s_exception_regular_coordinates_verified.json'));assert not typed['failed_denominators'];reference=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));generic=json.load(open('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_uniform_Koszul_certificate.json'))
print('CERT_KEYS',generic.keys(),flush=True)
def rat(c,p):
 c=fmpq(c);return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def pol(cs,z,p):return sum(rat(c,p)*pow(z,j,p)for j,c in enumerate(cs))%p
def typedpoly(cs,z,r,p):return sum((rat(a,p)+r*rat(b,p))*pow(z,j,p)for j,(a,b)in enumerate(cs))%p
def fraction(rec,z,r,p):return typedpoly(rec['numer'],z,r,p)*pow(typedpoly(rec['denom'],z,r,p),-1,p)%p
def setup(graph):
 for p in list(S.primerange(1009,10000)):
  if p%8!=1:continue
  try:
   gp=nmod_poly([rat(c,p)for c in graph['factor']],p)
   if gp.degree()!=graph['degree']:continue
   for root,mult in gp.roots():
    at=int(root)
    if mult!=1:continue
    r=pol(graph['r_phi_coefficients'],at,p)
    if r*r%p!=2:continue
    c=(-192+256*r)*pow(23,-1,p)%p;b=(3819-2700*r)*pow(2116,-1,p)%p;aux=c*at*(at*at-b)%p
    ys=list(map(int,S.sqrt_mod(aux,p,all_roots=True)));ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)))
    if len(ys)!=2 or len(ims)!=2:continue
    if any(not typedpoly(rec['denom'],at,r,p)for rec in typed['fractions']):continue
    return p,at,r,[(im,y)for im in ims for y in ys]
  except (ValueError,ZeroDivisionError):continue
 raise RuntimeError('no good split fiber found')
reports=[]
for graph in graphs:
 try:
  p,at,r,emb=setup(graph);F=Product(p,4);values=[fraction(rec,at,r,p)for rec in typed['fractions']]
  def gauss(ix):return F.vec([(values[ix[0]]+im*values[ix[1]])%p for im,y in emb])
  W=[gauss(ix)for ix in typed['W']];points=[]
  for row in typed['points_flat_a_b']:
   pp=[]
   for j in range(4):
    aa,bb=gauss(row[2*j]),gauss(row[2*j+1]);pp.append(aa+bb*F.vec([y for im,y in emb]))
   points.append(pp)
  print('DISTINCT_BOUNDARY_POINTS',len({tuple(v.v[0]for v in row)for row in points}),flush=True)
  C=(835-592*r)*pow(2116,-1,p)%p;k=(40*r-57)*pow(7,-1,p)%p;u=F((at*at-C*k)*pow((at*at-C)%p,-1,p)%p)
  def unit(n):
   if not n:raise NonUnitPivotError('zero full split norm')
  mm2=[[W[16*i+j].v[0]for j in range(16)]for i in range(16)];pp2=[];pivot2=0
  for col2 in range(16):
   pos2=next((ii for ii in range(pivot2,16)if mm2[ii][col2]),None)
   if pos2 is None:continue
   mm2[pivot2],mm2[pos2]=mm2[pos2],mm2[pivot2];iv2=pow(mm2[pivot2][col2],-1,p);mm2[pivot2]=[v*iv2%p for v in mm2[pivot2]]
   for ii in range(16):
    if ii!=pivot2:
     co2=mm2[ii][col2];mm2[ii]=[(v-co2*w)%p for v,w in zip(mm2[ii],mm2[pivot2])]
   pp2.append(col2);pivot2+=1
  print('PZERO_BOUNDARY_DEGREE2_RANK',pivot2,'BASIS',pp2,flush=True);assert pivot2==6
  Gwords=[{j:F.one}for j in pp2];G=[[row.get(j,F.zero)for j in range(16)]for row in Gwords];R=[[sum((W[16*i+k]*G[j][k]for k in range(16)),F.zero)for j in range(6)]for i in range(16)];A=[[sum((G[i][k]*R[k][j]for k in range(16)),F.zero)for j in range(6)]for i in range(6)]
  assert all(A[i][j]==-A[j][i]for i in range(6)for j in range(6))
  @functools.lru_cache(None)
  def pf(ix):
   if not ix:return F.one
   return sum(((-1 if j%2==0 else 1)*A[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
  pa=pf(tuple(range(6)));unit(pa.norm());AI=[[F.zero]*6 for _ in range(6)]
  for i,j in itertools.combinations(range(6),2):
   v=(-1 if (i+j+1)%2 else 1)*pf(tuple(k for k in range(6)if k not in [i,j]))/pa;AI[j][i]=v;AI[i][j]=-v
  assert all(sum((A[i][k]*AI[k][j]for k in range(6)),F.zero)==F(int(i==j))for i in range(6)for j in range(6))
  C2=[[sum((R[i][k]*AI[k][j]for k in range(6)),F.zero)for j in range(6)]for i in range(16)]
  mm=[[W[64*i+j].v[0]for j in range(64)]for i in range(4)];cols=[];pivot=0
  for col in range(64):
   pos=next((i for i in range(pivot,4)if mm[i][col]),None)
   if pos is None:continue
   mm[pivot],mm[pos]=mm[pos],mm[pivot];iv=pow(mm[pivot][col],-1,p);mm[pivot]=[v*iv%p for v in mm[pivot]]
   for i in range(4):
    if i!=pivot:
     co=mm[i][col];mm[i]=[(v-co*w)%p for v,w in zip(mm[i],mm[pivot])]
   cols.append(col);pivot+=1
   if pivot==4:break
  assert pivot==4
  M3=[[W[4*i+j]for j in range(4)]for i in range(64)];imag=F.vec([im for im,y in emb]);assert all(M3[i][j]==imag*W[64*j+i]for i in range(64)for j in range(4));B3=[M3[i]for i in cols];BI,det3=division_free_inverse_rows(B3,F,unit);C3=[[sum((row[k]*BI[k][j]for k in range(4)),F.zero)for j in range(4)]for row in M3];word=next(i for i,v in enumerate(W)if v.norm());C4=[[v/W[word]]for v in W]
  data={'representatives':{1:[{j:F.one}for j in range(4)],2:Gwords,3:[{j:F.one}for j in cols],4:[{word:F.one}]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:C2,3:C3,4:C4}}
  spaces={int(j):[points[k]for k in ids]for j,ids in reference['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in reference['filtration'].items()}
  result=certify(W,F,lambda v:v.v[0],p,spaces,points,table,int(reference['full']),unit_callback=unit,unit_pivot_search=True,coordinate_data=data);norms=result.pop('pivot_norms');assert len(norms)==189 and len(result['basis_trace'])==150 and all(norms)
  reports.append({'index':graph['index'],'status':'PASS','prime':p,'root':at,'r_root':r,'embeddings':emb,'outer_Pf_norm':pa.norm(),'outer_degree3_det_norm':det3.norm(),'degree3_columns':cols,'top_word':word,'full_unit_norm_values':norms,'filtration':result})
  print('PASS_LOCAL_EXCEPTION_COVER',graph['index'],graph['degree'],p,at,'189norms150ranks',time.monotonic()-st,flush=True)
 except Exception as exc:
  traceback.print_exc();reports.append({'index':graph['index'],'status':'FAIL','exception':repr(exc)})
 Path('work/4992_other_s_Pzero_minusdelta_collapsed_cover_verified.json').write_text(json.dumps({'status':'PASS_ALL_EIGHT_COVERS'if len(reports)==8 and all(v['status']=='PASS'for v in reports)else 'IN_PROGRESS_OR_FAILED','covers':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
