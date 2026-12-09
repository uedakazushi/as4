from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel';fam='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family';qd='scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics';old='scalar_quarter_two_point_balanced_nondeg_form_I_three_linear_conditional_finite_bound'
inp={'scope':'All closed parameter polynomial split of threeL kernel into nine coordinates with no parameter inversions; generic conditional original Punit candidate v4 nonzero via nonzero330minor. NO unconditional offaxis necessity or exhaustion.','family_input':'research_inputs/'+fam+'.json','quadric_input':'research_inputs/'+qd+'.json','quadric_proof':'research/proofs/'+qd.upper()+'.tex','prior_bound_proof':'research/proofs/'+old.upper()+'.tex','free_indices':[0,1,3,4,5,6,8,9,11],'prime':1009,'point':[2,3,7]}
for key in ['family_input','quadric_input','quadric_proof','prior_bound_proof']:inp[key+'_sha256']=hashlib.sha256(Path(inp[key]).read_bytes()).hexdigest()
prior=json.loads(Path('certificates/'+slug+'_certificate.json').read_text());inp['boundary_minor_source_indices']=prior['nonzero_boundary_minor_source_indices'];inp['boundary_minor_determinant']=66
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
code='''from pathlib import Path
import json,hashlib,itertools,functools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
ROOT=Path(__file__).resolve().parents[1];SLUG=SLUG_PLACEHOLDER;st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','quadric_input','quadric_proof','prior_bound_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['quadric_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();z=pc.constant(0);o=pc.constant(1);L=[[fmpq_mpoly(c,pc)for c in row]for row in D['linear_rows']];free=inp['free_indices'];assert free==[0,1,3,4,5,6,8,9,11]
G=[[z]*3 for _ in range(12)];G[0][0]=pc.constant(fmpq(-1,2));G[7][0]=pc.constant(fmpq(1,4));G[2][0]=x/2;G[2][1]=pc.constant(fmpq(3,2));G[10][2]=o
T=[[z]*12 for _ in range(9)];T[0][0]=o;T[0][7]=pc.constant(2)
for j,k in enumerate(free[1:],1):T[j][k]=o
E=[[o if i==k else z for k in free]for i in range(12)]
def mm(A,B):return [[sum((a*B[k][j]for k,a in enumerate(row)),z)for j in range(len(B[0]))]for row in A]
LG=mm(L,G);assert LG==[[o if i==j else z for j in range(3)]for i in range(3)];GL=mm(G,L);Pi=[[((o if i==j else z)-GL[i][j])for j in range(12)]for i in range(12)];B=mm(Pi,E)
assert mm(T,B)==[[o if i==j else z for j in range(9)]for i in range(9)];assert not any(c for row in mm(L,B)for c in row);assert not any(c for row in mm(T,G)for c in row);assert mm(B,T)==Pi
print('PASS_ALL_COEFFICIENTS_GLOBAL_SPLIT_KERNEL_FIVE_MATRIX_IDENTITIES',time.monotonic()-st,flush=True)
p=inp['prime'];point=inp['point'];ctx=nmod_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)),p);u=ctx.gens();zero=ctx.constant(0)
def ev(poly):
 a=sum((c*point[0]**int(m[0])*point[1]**int(m[1])*point[2]**int(m[2])for m,c in poly.to_dict().items()),fmpq(0));return int(a.numerator)*pow(int(a.denominator),-1,p)%p
v=[sum((ev(c)*u[k]for k,c in enumerate(row)),zero)for row in B];C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((ev(fmpq_mpoly(c,pc))*v[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=q;C[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
def evaluate_quad(ss):
 out=zero
 for m,c in fmpq_mpoly(ss,src).to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for j in range(3):co=co*pow(point[j],int(m[12+j]),p)%p
  term=ctx.constant(co)
  for j in range(12):
   if m[j]:term*=v[j]**int(m[j])
  out+=term
 return out
Q=[evaluate_quad(ss)for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];Pf=[pf(ix)for ix in itertools.combinations(range(12),8)]
# v4 is the fourth free variable, u3, and is set to zero on this boundary.
assert free[3]==4;bv=[zero if j==3 else g for j,g in enumerate(u)];Q=[a.compose(*bv)for a in Q];Pf=[a.compose(*bv)for a in Pf];vars8=[g for j,g in enumerate(u)if j!=3];source=[a*vars8[i]*vars8[j]for a in Q for i in range(8)for j in range(i,8)]+Pf;assert len(source)==1035
mons=[]
for tup in itertools.combinations_with_replacement([j for j in range(9)if j!=3],4):
 ee=[0]*9
 for j in tup:ee[j]+=1
 mons.append(tuple(ee))
assert len(mons)==330;ds=[a.to_dict()for a in source];M=nmod_mat([[int(dd.get(m,0))for dd in ds]for m in mons],p);R,rk=M.rref();assert rk==330;columns=[next(j for j in range(1035)if R[i,j])for i in range(330)];det=int(nmod_mat([[int(ds[j].get(m,0))for j in columns]for m in mons],p).det());assert det
assert columns==inp['boundary_minor_source_indices']and det==inp['boundary_minor_determinant']
report={'status':'PASS_GLOBAL_SPLIT_THREE_LINEAR_KERNEL_AND_GENERIC_V4_NORMALIZATION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'global_all_closed_polynomial_matrix_identities':['L*G=I3','T*B=I9','L*B=0','T*G=0','B*T+G*L=I12'],'free_coordinate_order':['v0+2*v7','v1','v3','v4','v5','v6','v8','v9','v11'],'right_inverse_G':[[str(c)for c in row]for row in G],'polynomial_kernel_basis_B':[[str(c)for c in row]for row in B],'inverse_coordinate_matrix_T':[[str(c)for c in row]for row in T],'parameter_inversions':[],'boundary':'v4=0 with threeL assumed','boundary_matrix_shape':[330,1035],'nonzero_boundary_minor_order':330,'nonzero_boundary_minor_prime':p,'nonzero_boundary_minor_point':point,'nonzero_boundary_minor_source_indices':columns,'nonzero_boundary_minor_determinant':det,'generic_conditional_candidate_v4_nonzero':True,'threeL_unconditional_necessity_claim':False,'candidate_exhaustion_claim':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Global polynomial coordinates do not prove offaxis threeL necessity.','v4 nonzero is a geometric generic conditional statement, not an allclosed statement.','No generic or offaxis candidate exhaustion, independent audit or full AS4 classification.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],det,report['seconds'],flush=True)
'''.replace('SLUG_PLACEHOLDER',repr(slug))
Path('code/verify_'+slug+'.py').write_text(code);print('PREPARED',slug)
