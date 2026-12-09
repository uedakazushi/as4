from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_generic_axis_unconditional_exhaustion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_all_closed_three_linear_necessities'
inp=json.loads(Path('research_inputs/'+parent+'.json').read_text());inp['scope']='Geometric generic first-I axis y=t=0: all original Punit rank<=6 candidates are exactly twelve distinct known Koszul AS points, six graded classes per sign/allAutGm; no allclosed/offaxis claim.'
for key,value in {'all_closed_linear_proof':'research/proofs/'+parent.upper()+'.tex','all_closed_linear_certificate':'certificates/'+parent+'_certificate.json','constructed_generic_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_GENERIC_THREE_PARAMETER_AS_FAMILY.tex','coordinate_table':'research_inputs/'+slug+'_M4_coordinates.json.gz','nonzero_minor':'research_inputs/'+slug+'_rank_minor.json','function_field_backend':'code/exact_gaussian_multivariate_function.py'}.items():inp[key]=value
shutil.copyfile('work/3869_generic_axis_M4_coordinates.json.gz',inp['coordinate_table']);shutil.copyfile('work/3872_M4_nonzero_minor.json',inp['nonzero_minor'])
for key in ['all_closed_linear_proof','all_closed_linear_certificate','constructed_generic_proof','coordinate_table','nonzero_minor','function_field_backend']:inp[key+'_sha256']=hashlib.sha256(Path(inp[key]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
base=Path('code/verify_'+parent+'.py').read_text().split('work=ROOT')[0];base=base.replace("SLUG='"+parent+"'","SLUG='"+slug+"'")
extra='''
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
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(base+extra)
print('PREPARED',slug)
