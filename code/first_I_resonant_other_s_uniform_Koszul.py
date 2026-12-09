"""Finite original apolar proof with independent rank witnesses and exact open."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import full_norm
from first_I_resonant_fzero_uniform_Koszul import echelon
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from first_I_resonant_other_s_rational_model import construct_rational_model

def verify_uniform_other_s(root,literals):
 st=time.monotonic();model=construct_rational_model(root,literals);B,F,Q,W,R,points,uF=[model[k]for k in ['B','F','Q','W','R','points','u']];embedding=literals['sample_embedding'];p,at,im,roots=embedding;assert S.isprime(p)and(im*im+1)%p==0 and roots[0]*roots[0]%p==2
 def scalar(c,p):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def ev(v,at,im,roots,p):
  if isinstance(v,GaussianMultivariateFraction):return(scalar(v.real(at),p)+im*scalar(v.imag(at),p))*pow(scalar(v.den(at),p),-1,p)%p
  return(ev(v.a,at,im,roots[:-1],p)+roots[-1]*ev(v.b,at,im,roots[:-1],p))%p
 assert roots[1]*roots[1]%p==ev(Q.square,at,im,roots[:-1],p);sample=lambda v:ev(v,at,im,roots,p);assert len({tuple(sample(v)for v in row)for row in points})==6
 reference=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text());spaces={int(j):[points[k]for k in ids]for j,ids in reference['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in reference['filtration'].items()}
 def unit(v):
  if not full_norm(v):raise NonUnitPivotError('zero norm')
 
 # Outer rank proofs and exact canonical coordinates over F, before auxiliary Q.
 Gwords=[{1:F.one,4:F.one},{3:F.one,12:F.one},{7:uF,13:uF},{11:uF,14:uF},{15:F.one},{5:uF}];G=[[row.get(j,F.zero)for j in range(16)]for row in Gwords]
 A=[[sum((G[i][k]*R[k][j]for k in range(16)if G[i][k]and R[k][j]),F.zero)for j in range(6)]for i in range(6)]
 assert all(A[i][j]==-A[j][i]for i in range(6)for j in range(6))
 assert all(R[i][j]==sum((W[16*i+k]*G[j][k]for k in range(16)if W[16*i+k]and G[j][k]),F.zero)for i in range(16)for j in range(6))
 @functools.cache
 def pfa(ix):
  if not ix:return F.one
  return sum(((-1 if j%2==0 else 1)*A[ix[0]][ix[j]]*pfa(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
 pa=pfa(tuple(range(6)));assert full_norm(pa);AI=[[F.zero]*6 for _ in range(6)]
 for i,j in itertools.combinations(range(6),2):
  v=(-1 if (i+j+1)%2 else 1)*pfa(tuple(k for k in range(6)if k not in [i,j]))/pa;AI[j][i]=v;AI[i][j]=-v
 assert all(sum((A[i][k]*AI[k][j]for k in range(6)),F.zero)==F(int(i==j))for i in range(6)for j in range(6))
 C2=[[sum((R[i][k]*AI[k][j]for k in range(6)if R[i][k]and AI[k][j]),F.zero)for j in range(6)]for i in range(16)]
 print('PASS_OUTER_RANK6_AND_CANONICAL_DEGREE2_COORDINATES',time.monotonic()-st,flush=True)
 # Degree3 rows correspond to a positive first-flattening minor by cyclicity.
 mm=[[sample(Q(W[64*i+j]))for j in range(64)]for i in range(4)];pivot=0;cols=[]
 for col in range(64):
  k=next((k for k in range(pivot,4)if mm[k][col]),None)
  if k is None:continue
  mm[pivot],mm[k]=mm[k],mm[pivot];iv=pow(mm[pivot][col],-1,p);mm[pivot]=[v*iv%p for v in mm[pivot]]
  for k in range(4):
   if k!=pivot:
    co=mm[k][col];mm[k]=[(a-co*b)%p for a,b in zip(mm[k],mm[pivot])]
  cols.append(col);pivot+=1
  if pivot==4:break
 assert pivot==4
 M3=[[W[4*i+j]for j in range(4)]for i in range(64)];assert all(M3[i][j]==F(S.I)*W[64*j+i]for i in range(64)for j in range(4));B3=[M3[i]for i in cols];aug=[row+[F(int(i==j))for j in range(4)]for i,row in enumerate(B3)];red,piv=echelon(aug,8,F);assert piv==list(range(4));BI=[row[4:]for row in red];assert all(sum((B3[i][k]*BI[k][j]for k in range(4)),F.zero)==F(int(i==j))for i in range(4)for j in range(4))
 C3=[[sum((row[k]*BI[k][j]for k in range(4)),F.zero)for j in range(4)]for row in M3];word=next(i for i,v in enumerate(W)if full_norm(v));C4=[[v/W[word]]for v in W];coordinates={1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:C2,3:C3,4:C4};reps={1:[{j:F.one}for j in range(4)],2:Gwords,3:[{j:F.one}for j in cols],4:[{word:F.one}]};data={'representatives':reps,'coordinates':coordinates}
 print('PASS_OUTER_RANK4_CYCLIC_AND_CANONICAL_ALL_APOLAR_COORDINATES',cols,word,time.monotonic()-st,flush=True)
 
 result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(reference['full']),unit_callback=unit,unit_pivot_search=True,coordinate_data=data);norms=result.pop('pivot_norms');assert len(norms)==189 and len(result['basis_trace'])==150 and all(full_norm(v)for v in norms)
 det3=F.zero
 for permutation in itertools.permutations(range(4)):
  sign=(-1)**sum(permutation[i]>permutation[j]for i in range(4)for j in range(i+1,4));term=F(sign)
  for i,j in enumerate(permutation):term*=B3[i][j]
  det3+=term
 assert full_norm(det3)
 polys={}
 def put(poly):
  assert poly;polys[str(poly)]=poly
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):put(v.den)
  else:walk(v.a);walk(v.b)
 def unitnorm(v):
  n=full_norm(v);assert n;walk(n);put(n.real*n.real+n.imag*n.imag)
 for v in W+[v for row in R for v in row]+[v for row in points for v in row]+[uF,model['eta'],Q.square]:walk(v)
 for degree in coordinates:
  for row in coordinates[degree]:
   for v in row:walk(v)
  for row in reps[degree]:
   for v in row.values():walk(v)
 for v in [pa,det3,W[word],uF]+norms:unitnorm(v)
 D=fmpq_poly([1])
 for poly in polys.values():
  dd=poly.to_dict();degree=max(e[0]for e in dd);ff=fmpq_poly([dd.get((j,),0)for j in range(degree+1)])
  if ff.degree()==0:continue
  ff=ff/ff.leading_coefficient();sf=ff//ff.gcd(ff.derivative());D*=sf//D.gcd(sf)
 assert D.degree()==221 and D.gcd(D.derivative()).degree()==0 and list(map(str,D.coeffs()))==literals['localization_D_coefficients']
 def encode(v):
  if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
  return[encode(v.a),encode(v.b)]
 return {'status':'PASS_FRESH_ORIGINAL_RATIONALIZED_OTHER_S_FINITE_KOSZUL_ON_EXPLICIT_D221_OPEN','fresh_original_model_seconds':model['model_seconds'],'sample_embedding':embedding,'separate_outer_rank_proofs':{'degree1_3_positive_minor_columns':cols,'degree2_alternating6_Pfaffian_full_norm':encode(full_norm(pa)),'degree3_4minor_full_norm':encode(full_norm(det3)),'degree4_nonzero_word':word,'degree4_top_full_norm':encode(full_norm(W[word]))},'finite_filtration':result,'inner_full_nonzero_norms':189,'full_inner_norms':[encode(full_norm(v))for v in norms],'all_source_coordinate_and_point_denominators_and_all_norm_numerators_supported':True,'localization_D_degree':D.degree(),'localization_D_coefficients':list(map(str,D.coeffs())),'canonical_apolar_coordinates_rank_independence_verified_separately':True,'auxiliary_curve_j':1728,'all_closed_D_nonzero_AS_uses_written_localization_proof':True,'seconds':time.monotonic()-st}
