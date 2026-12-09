from pathlib import Path
import json,hashlib,sys,time,itertools,functools,subprocess,os
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_generic_axis_unconditional_exhaustion'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','parent_linear_proof','parent_linear_certificate','necessary_quadrics_input','necessary_quadrics_proof','origin_AS_proof','constructed_axis_proof','normalizer_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
st=time.monotonic();D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['necessary_quadrics_input']).read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x',));g=ctx.gens();v=g[:12];x=g[-1];Z=ctx.constant(0);O=ctx.constant(1);pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[Z]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((fmpq_mpoly(co,pc).compose(x,Z,Z)*v[k]for k,co in enumerate(row)if co!='0'),Z);C[i][j]=q;C[j][i]=-q
@functools.lru_cache(None)
def pf(ix):
 if not ix:return O
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
sc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));quad=[fmpq_mpoly(q,sc).compose(*v,x,Z,Z)for q in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];border=[pf(tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)));raw=quad+border
nc=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('q',));ug=nc.gens();u=ug[:12];q=ug[-1];zero=nc.constant(0);one=nc.constant(1);alpha=inp['coordinate_weights_alpha'];checkctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(12))+('xx',));cg=checkctx.gens();cu=cg[:12];cx=cg[-1];records=[]
def descend(poly):
 groups={}
 for m,c in poly.to_dict().items():
  e=int(m[12])+sum(alpha[j]*int(m[j])for j in range(12));res=e%3;key=tuple(int(m[j])for j in range(12))+(e//3,);groups.setdefault(res,{})[key]=c
 assert len(groups)<=1
 res=next(iter(groups),0);out=nc.from_dict(next(iter(groups.values()),{}));left=poly.compose(*[cx**a*cu[j]for j,a in enumerate(alpha)],cx);right=cx**res*out.compose(*cu,cx**3);assert left==right
 return out,res
F=[]
for i,p in enumerate(raw):
 ff,res=descend(p);F.append(ff);records.append({'source_index':i,'x_character':res,'q_polynomial_sha256':hashlib.sha256(str(ff).encode()).hexdigest()})
PP,pr=descend(P);assert pr==0
L=[]
for row,res in zip(D['linear_rows'],[0,1,2]):
 rawL=sum((fmpq_mpoly(co,pc).compose(x,Z,Z)*v[k]for k,co in enumerate(row)),Z);ll,character=descend(rawL);assert character==res;L.append(ll)
assert L[0]==u[0]-4*q*u[5]+6*u[7];assert L[1]==u[0]+fmpq(2,3)*u[2]+fmpq(4,3)*q*u[5]+fmpq(2,3)*u[7]-4*u[9];assert L[2]==-u[0]+u[10]-3*u[5]-2*u[7]+2*u[9]

import gzip
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
for key in ['all_closed_linear_proof','all_closed_linear_certificate','constructed_generic_proof','coordinate_table','nonzero_minor','function_field_backend']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
parent=json.loads((ROOT/inp['all_closed_linear_certificate']).read_text());assert parent['all_nonzero_x_original_candidate_threeL_necessary'] and parent['geometric_generic_axis_original_Punit_candidates_v11_nonzero']
nv=[4*q*u[5]-6*u[7],u[1],-8*q*u[5]+8*u[7]+6*u[9],u[3],u[4],u[5],u[6],u[7],u[8],u[9],(4*q+3)*u[5]-4*u[7]-2*u[9],u[11]];free_variables=[1,3,4,5,6,7,8,9,11];qb=[f.compose(*nv,q)for f in F[:15]];fb=[descend(pf(ix))[0].compose(*nv,q)for ix in itertools.combinations(range(12),8)];PB=PP.compose(*nv,q);mon2=[u[i]*u[j]for ii,i in enumerate(free_variables)for j in free_variables[ii:]];source=[a*m for a in qb for m in mon2]+fb;assert len(source)==1170
keys=[]
for tup in itertools.combinations_with_replacement(free_variables,4):
 ee=[0]*12
 for j in tup:ee[j]+=1
 keys.append(sum(e<<(4*j)for j,e in enumerate(ee)))
assert len(keys)==495
K=GaussianMultivariateFunctionField('q');fc=K.context
def lift(p):return GaussianMultivariateFraction(K,p,K.polynomial_zero,K.polynomial_one,False)
table=json.loads(gzip.decompress((ROOT/inp['coordinate_table']).read_bytes()));basis=table['free_monomial_keys'];coords={int(k):{int(j):GaussianMultivariateFraction(K,fmpq_mpoly(c[0],fc),K.polynomial_zero,fmpq_mpoly(c[1],fc))for j,c in dd.items()}for k,dd in table['coordinates'].items()};assert len(basis)==24 and set(coords)==set(keys);assert all((k>>44)&15 for k in basis)
for j,k in enumerate(basis):assert coords[k]=={j:K.one}
def terms(poly):
 dd={}
 for m,c in poly.to_dict().items():
  key=sum(int(m[j])<<(4*j)for j in range(12));e=(int(m[12]),);dd.setdefault(key,{})[e]=c
 return {k:lift(fc.from_dict(d))for k,d in dd.items()}
def combine(dd):
 out={}
 for k,c in dd.items():
  for j,a in coords[k].items():out[j]=out.get(j,K.zero)+c*a
 return {j:a for j,a in out.items()if a}
for n,ss in enumerate(source):
 assert not combine(terms(ss)),n
 if n%200==0:print('PASS_ORIGINAL_QQ_FUNCTION_KERNEL',n,time.monotonic()-st,flush=True)
# A NONZERO minor, rather than vanishing modular reductions, proves the lower rank.
minor=json.loads((ROOT/inp['nonzero_minor']).read_text());prime=minor['prime'];sample=minor['q_value'];rr=minor['source_indices'];cc=minor['monomial_indices'];assert len(rr)==len(cc)==471 and len(set(rr))==len(set(cc))==471;column_position={keys[c]:j for j,c in enumerate(cc)};rows=[]
for i in rr:
 row=[0]*471
 for m,c in source[i].to_dict().items():
  key=sum(int(m[j])<<(4*j)for j in range(12))
  if key in column_position:
   j=column_position[key];row[j]=(row[j]+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(sample,int(m[12]),prime))%prime
 rows.append(row)
det=int(nmod_mat(rows,prime).det());assert det==minor['determinant_mod_prime'] and det!=0
print('PASS_EXACT_SOURCE_RANK471_AND_COORDINATES',det,time.monotonic()-st,flush=True)
unit=1<<44;mat={j:[coords[k-unit+(1<<(4*j))]for k in basis]for j in free_variables if j!=11}
def mv(M,v):
 out={}
 for k,c in v.items():
  for j,a in M[k].items():out[j]=out.get(j,K.zero)+c*a
 return {j:a for j,a in out.items()if a}
pd=terms(PB);PM=[]
for col in range(24):
 out={}
 for key,c in pd.items():
  vv={col:c}
  for j in mat:
   for _ in range((key>>(4*j))&15):vv=mv(mat[j],vv)
  for j,a in vv.items():out[j]=out.get(j,K.zero)+a
 PM.append({j:a for j,a in out.items()if a})
def rank(M):
 piv={}
 for col in M:
  dd=col.copy()
  while dd:
   r=min(dd)
   if r not in piv:
    a=dd[r];piv[r]={j:c/a for j,c in dd.items()};break
   a=dd[r]
   for j,c in piv[r].items():
    z=dd.get(j,K.zero)-a*c
    if z:dd[j]=z
    else:dd.pop(j,None)
 return len(piv)
prank=rank(PM);assert prank==12
report={'status':'PASS_GENERIC_AXIS_ORIGINAL_PUNIT_CANDIDATES_EXHAUSTED_BY_TWELVE_AS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'original_degree4_relation_source_count':1170,'homogeneous_degree4_monomial_count':495,'exact_source_rank':471,'source_coordinate_kernel_identity_count':1170,'identity_basis_coordinate_count':24,'nonzero_minor_prime':prime,'nonzero_minor_q':sample,'nonzero_minor_determinant':det,'all_basis_monomials_v11_divisible':True,'affine_basis_degree_at_most':3,'finite_quotient_dimension_upper_bound':24,'exact_P_multiplication_matrix_size':24,'exact_P_multiplication_matrix_rank':prank,'Punit_length_upper_bound':12,'known_distinct_constructed_Koszul_AS_lower_bound':12,'generic_original_geometric_candidate_count':12,'generic_original_geometric_candidates_all_Koszul_AS':True,'generic_graded_classes_per_sign':6,'generic_graded_automorphism_groups':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Geometric generic axis only; no ambient allclosed axis exhaustion.','Reduced length12 statement applies to the necessary scheme; original candidate assertion is geometric.','Offaxis necessity, full AS4 classification, independent audit and novelty search remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
