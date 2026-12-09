"""Exact finite exception graphs, regular projective points and all-embedding unit covers."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_resonant_other_s_rational_model import construct_rational_model
from finite_split_fiber_product import Product
from exact_etale_matrix_inverse import division_free_inverse_rows
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
def rat(c,p):
 c=fmpq(c);return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def pol(cs,z,p):return sum(rat(c,p)*pow(z,j,p)for j,c in enumerate(cs))%p
def typedpoly(cs,z,r,p):return sum((rat(a,p)+r*rat(b,p))*pow(z,j,p)for j,(a,b)in enumerate(cs))%p
def fraction(rec,z,r,p):return typedpoly(rec['numer'],z,r,p)*pow(typedpoly(rec['denom'],z,r,p),-1,p)%p

def validate_embedding(graph,p,at,r,emb,typed):
 assert S.isprime(p) and p%8==1
 g=fmpq_poly(list(map(fmpq,graph['factor'])))
 assert pol(graph['factor'],at,p)==0 and pol(list(map(str,g.derivative().coeffs())),at,p)!=0
 assert r==pol(graph['r_phi_coefficients'],at,p) and r*r%p==2
 c=(-192+256*r)*pow(23,-1,p)%p;b=(3819-2700*r)*pow(2116,-1,p)%p;aux=c*at*(at*at-b)%p;assert aux
 ys=list(map(int,S.sqrt_mod(aux,p,all_roots=True)));ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)))
 assert len(ys)==len(ims)==2 and emb==[[im,y]for im in ims for y in ys]
 assert all(typedpoly(rec['denom'],at,r,p)for rec in typed['fractions'])

def regular_coordinates(root,uniform,projective,literals):
 st=time.monotonic()
 model=construct_rational_model(root,uniform);B,F,Q=model['B'],model['F'],model['Q']
 def decode(v,K):
  if isinstance(K,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(K,fmpq_mpoly(v['real'],K.context),fmpq_mpoly(v['imag'],K.context),fmpq_mpoly(v['den'],K.context))
  return NativeQuadraticFraction(K,decode(v[0],K.base),decode(v[1],K.base))
 scale=decode(projective['scale_from_original_invariant_frame'],F);W=[scale*v for v in model['W']]
 points=[];weights=literals['normalizing_linear_form']
 for row in model['points']:
  lin=sum((v*w for v,w in zip(row,weights)),Q.zero);assert lin
  points.append([v/lin for v in row]);assert sum((v*w for v,w in zip(points[-1],weights)),Q.zero)==Q.one
 print('PASS_EXACT_PROJECTIVE_POINT_RENORMALIZATION',time.monotonic()-st,flush=True)
 z=S.Symbol('z');K=S.QQ.algebraic_field(S.sqrt(2));T=K.frac_field(z);ring=T.field.ring;rr=K.from_sympy(S.sqrt(2))
 def poly(v):return ring.from_dict({e:K.convert(S.QQ(int(c.numerator),int(c.denominator)))for e,c in v.to_dict().items()})
 def frac(num,den):return T.field.new(poly(num),poly(den))
 def pair(v):
  return [frac(getattr(v.a,p),v.a.den)+rr*frac(getattr(v.b,p),v.b.den)for p in ['real','imag']]
 def co(c):
  cs=c.to_list();assert len(cs)<=2
  vals=[S.QQ.zero]*(2-len(cs))+cs
  return [str(vals[1]),str(vals[0])]
 def encpoly(p):
  d=p.to_dict();deg=max((e[0]for e in d),default=0)
  return [co(d.get((j,),K.zero))for j in range(deg+1)]
 def encode(v):return {'numer':encpoly(v.numer),'denom':encpoly(v.denom)}
 def coeff_residue(pp,phi,g):
  ans=fmpq_poly([])
  for j,(a,b)in enumerate(pp):ans+=(fmpq_poly([0]*j+[fmpq(a)])+phi*fmpq_poly([0]*j+[fmpq(b)]))
  return ans%g
 graphs=literals['extra_graphs'];fails=[];all_fracs=[]
 def register(v,label):
  enc=encode(v)
  for graph in graphs:
   g=fmpq_poly(list(map(fmpq,graph['factor'])));phi=fmpq_poly(list(map(fmpq,graph['r_phi_coefficients'])));den=coeff_residue(enc['denom'],phi,g)
   if not den:fails.append([label,graph['index']])
  all_fracs.append(enc);return len(all_fracs)-1
 wdata=[[register(v,f'W{i}:{j}')for j,v in enumerate(pair(w))]for i,w in enumerate(W)]
 print('PASS_TYPED_PRIMITIVE_W_COORDINATES',len(all_fracs),'fails',len(fails),time.monotonic()-st,flush=True)
 pdata=[[[register(v,f'point{i}:{j}:{k}')for k,v in enumerate(pair(q))]for j,w in enumerate(row)for q in [w.a,w.b]]for i,row in enumerate(points)]
 print('PASS_TYPED_NORMALIZED_POINT_COORDINATES',len(all_fracs),'fails',fails,time.monotonic()-st,flush=True)
 assert not fails
 return {'fractions':all_fracs,'W':wdata,'points_flat_a_b':pdata,'failed_denominators':fails}

def verify_local_covers(typed,literals,generic,reference):
 st=time.monotonic();graphs=literals['extra_graphs']
 reports=[]
 for graph,expected in zip(graphs,literals['local_covers']):
  p,at,r,emb=expected['prime'],expected['root'],expected['r_root'],expected['embeddings'];validate_embedding(graph,p,at,r,emb,typed);F=Product(p,4);values=[fraction(rec,at,r,p)for rec in typed['fractions']]
  def gauss(ix):return F.vec([(values[ix[0]]+im*values[ix[1]])%p for im,y in emb])
  W=[gauss(ix)for ix in typed['W']];points=[]
  for row in typed['points_flat_a_b']:
   pp=[]
   for j in range(4):
    aa,bb=gauss(row[2*j]),gauss(row[2*j+1]);pp.append(aa+bb*F.vec([y for im,y in emb]))
   points.append(pp)
  assert len({tuple(v.v[0]for v in row)for row in points})==6
  C=(835-592*r)*pow(2116,-1,p)%p;k=(40*r-57)*pow(7,-1,p)%p;u=F((at*at-C*k)*pow((at*at-C)%p,-1,p)%p)
  def unit(n):
   if not n:raise NonUnitPivotError('zero full split norm')
  Gwords=[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:u,13:u},{11:u,14:u},{15:F.one},{5:u}];G=[[row.get(j,F.zero)for j in range(16)]for row in Gwords];R=[[sum((W[16*i+k]*G[j][k]for k in range(16)),F.zero)for j in range(6)]for i in range(16)];A=[[sum((G[i][k]*R[k][j]for k in range(16)),F.zero)for j in range(6)]for i in range(6)]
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
  assert result['basis_trace']==generic['finite_filtration']['basis_trace']
  assert json.loads(json.dumps(result))==expected['filtration'] and norms==expected['full_unit_norm_values']
  assert cols==expected['degree3_columns'] and word==expected['top_word'] and pa.norm()==expected['outer_Pf_norm'] and det3.norm()==expected['outer_degree3_det_norm']
  reports.append({'index':graph['index'],'status':'PASS','prime':p,'root':at,'r_root':r,'embeddings':emb,'outer_Pf_norm':pa.norm(),'outer_degree3_det_norm':det3.norm(),'degree3_columns':cols,'top_word':word,'full_unit_norm_values':norms,'filtration':result})
  print('PASS_LOCAL_EXCEPTION_COVER',graph['index'],graph['degree'],p,at,'189norms150ranks',time.monotonic()-st,flush=True)
 return reports

def verify_exception_graphs(uniform,projective,literals):
 st=time.monotonic();D=fmpq_poly(list(map(fmpq,uniform['localization_D_coefficients'])));aa=[];bb=[];ma,mb=fmpq(1),fmpq(0)
 for c in D.coeffs():
  aa.append(c*ma);bb.append(c*mb);ma,mb=(1273*ma+1800*mb)/23,(900*ma+1273*mb)/23
 A,B=fmpq_poly(aa),fmpq_poly(bb);E=fmpq_poly(list(map(fmpq,projective['two_chart_E77_coefficients'])));assert E==D.gcd(A*A-2*B*B);product=fmpq_poly([1]);z=fmpq_poly([0,1]);degrees=[]
 def irreducible(g):
  fac=g.factor()[1];assert len(fac)==1 and fac[0][0].degree()==g.degree() and fac[0][1]==1
 def exclusions(phi,g):
  C=(835-592*phi)/2116;k=(40*phi-57)/7;b=(3819-2700*phi)/2116;a=(1273-900*phi)/2116
  return {'u_infty':z*z-C,'u_zero':z*z-C*k,'Pzero_u_delta':z*z-b,'nonAS_u_delta2':z*z-a,'Pzero_u_minusdelta':z*z+a}
 assert len(literals['extra_graphs'])==len(literals['local_covers'])==8
 for index,row in enumerate(literals['extra_graphs']):
  assert row['index']==index;g=fmpq_poly(list(map(fmpq,row['factor'])));irreducible(g);assert g.degree()==row['degree'];product*=g;degrees.append(g.degree());gg,iv,_=B.xgcd(g);assert gg==1;phi=(-A*iv)%g;assert list(map(str,phi.coeffs()))==row['r_phi_coefficients'];assert not (phi*phi-2)%g and not (A+phi*B)%g and A.gcd(g)==1
  assert all(v.gcd(g)==1 for v in [z]+list(exclusions(phi,g).values()))
  c=(-192+256*phi)/23;b=(3819-2700*phi)/2116;assert (c*z*(z*z-b)).gcd(g)==1
 assert degrees==[2,2,2,2,4,4,20,20]
 known=[]
 for row in literals['known_graphs']:
  g=fmpq_poly(list(map(fmpq,row['factor'])));irreducible(g);product*=g;assert g.degree()==row['degree']
  if g==z:
   assert not A%g and not B%g;known.append('z0_known_AS_boundary');continue
  phi=fmpq_poly(list(map(fmpq,row['r_phi_coefficients'])));assert not (phi*phi-2)%g and not (A+phi*B)%g and A.gcd(g)==1 and B.gcd(g)==1
  actual={str(sign):[name for name,v in exclusions(sign*phi,g).items()if not v%g]for sign in [1,-1]};assert actual==row['geometric_exclusions_by_r_graph'];assert len(actual['1'])==1 and actual['-1']==[] and row['opposite_reflected_D_unit'];known+=actual['1']
 assert product==E and product.gcd(product.derivative()).degree()==0
 assert sorted(known)==sorted(['z0_known_AS_boundary','u_zero','u_infty','nonAS_u_delta2','nonAS_u_delta2','Pzero_u_minusdelta','Pzero_u_delta'])
 return {'status':'PASS_EXACT_E77_COMPLETE_FACTOR_AND_R_GRAPH_PARTITION','extra_degrees':degrees,'known_degree':21,'extra_degree':56,'known_selected_graphs':known,'opposite_r_graph_always_already_AS_by_reflected_D':True,'auxiliary_extension_etale_on_all_extra_graphs':True,'seconds':time.monotonic()-st}
