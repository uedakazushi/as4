"""Fresh nonzero specialization minors proving a generic conditional bound.
Finite-field arithmetic is used solely to exhibit nonzero rational-function
minors: a nonzero reduced determinant proves the characteristic-zero minor
nonzero. No affine saturated special-fiber length is lifted as an upper bound.
"""
from pathlib import Path
import hashlib,json,itertools,functools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat,fmpq
ROOT=Path(__file__).resolve().parents[1];st=time.monotonic();SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_three_linear_conditional_finite_bound';ip=ROOT/'research_inputs'/(SLUG+'.json');D=json.loads(ip.read_text())
for dep in D['dependencies']:assert hashlib.sha256((ROOT/dep['path']).read_bytes()).hexdigest()==dep['sha256']
par=json.loads((ROOT/D['dependencies'][0]['path']).read_text());qd=json.loads((ROOT/D['dependencies'][1]['path']).read_text());p=D['prime'];point=D['point'];free=D['free_coordinates'];assert p==1009 and point==[2,3,7] and free==[1,3,4,5,6,7,8,9,11]
pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');ctx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)),p,ordering='lex');v=ctx.gens();zero=ctx.constant(0)
def param_eval(text):
 q=fmpq_mpoly(text,pc);s=sum((c*point[0]**m[0]*point[1]**m[1]*point[2]**m[2]for m,c in q.to_dict().items()),fmpq(0));return int(s.numerator)*pow(int(s.denominator),-1,p)%p
def qeval(text):
 out={}
 for m,c in fmpq_mpoly(text,src).to_dict().items():
  a=int(c.numerator)*pow(int(c.denominator),-1,p)*pow(point[0],m[12],p)*pow(point[1],m[13],p)*pow(point[2],m[14],p)%p;ex=m[:12];out[ex]=(out.get(ex,0)+a)%p
 return ctx.from_dict(out)
Q=[qeval(s)for s in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]]
pairs=list(itertools.combinations(range(12),2));assert len(par['global_kernel_numerator'])==66;C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in zip(par['global_kernel_numerator'],pairs):C[i][j]=sum((param_eval(c)*v[k]for k,c in enumerate(row)if c!='0'),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Pf=[pf(ix)for ix in itertools.combinations(range(12),8)]
rc=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in free),p,ordering='lex');rv=rc.gens();rz=rc.constant(0);sub=[rz for _ in range(12)]
for j,g in zip(free,rv):sub[j]=g
pivots=[]
for k,row in zip(par['linear_solved_coordinates'],par['linear_rows']):
 co=[param_eval(c)for c in row];pivots.append(co[k]);assert co[k];sub[k]=-sum((co[j]*sub[j]for j in range(12)if j!=k),rz)*pow(co[k],-1,p)
assert pivots==[(-42)%p,pow(3,-1,p)*2%p,1]
for row in par['linear_rows']:assert not sum((param_eval(c)*sub[j]for j,c in enumerate(row)),rz)
qr=[q.compose(*sub)for q in Q];pr=[q.compose(*sub)for q in Pf];checks=[]
for record in D['records']:
 boundary=record['boundary_v11_zero']
 if boundary:
  ring=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in free[:-1]),p,ordering='lex');gv=ring.gens();polys=[q.compose(*gv,ring.constant(0))for q in qr+pr];nv=8
 else:ring=rc;gv=rv;polys=qr+pr;nv=9
 cols=[]
 for k,q in enumerate(polys):
  dd=2 if k<15 else 0
  for ii in itertools.combinations_with_replacement(range(nv),dd):
   f=q
   for j in ii:f*=gv[j]
   cols.append(f)
 mons=[]
 for ii in itertools.combinations_with_replacement(range(nv),4):
  ex=[0]*nv
  for j in ii:ex[j]+=1
  mons.append(tuple(ex))
 assert [len(mons),len(cols)]==record['shape'];rows=record['minor_rows'];columns=record['minor_columns'];assert len(rows)==len(columns)==record['rank'];ds=[cols[j].to_dict()for j in columns];M=nmod_mat([[int(q.get(mons[i],0))for q in ds]for i in rows],p);det=int(M.det());assert det==record['minor_determinant_mod_prime']and det
 checks.append({'boundary_v11_zero':boundary,'full_matrix_shape':record['shape'],'nonzero_minor_order':len(rows),'nonzero_minor_determinant_mod_prime':det})
assert checks[0]['nonzero_minor_order']==471 and checks[1]['nonzero_minor_order']==330
R={'status':'PASS_FIRST_FORM_THREE_LINEAR_CONDITIONAL_GENERIC_FINITE_BOUND24_NO_V11_BOUNDARY','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'computation_status':'passed','audit_status':'pending','novelty_status':'unsearched','original_kernel_and_all495_Pf_rebuilt':True,'rational_coefficients_specialized_before_modular_reduction':True,'linear_pivots_mod_prime':pivots,'nonzero_minors':checks,'generic_degree4_quotient_upper_bound':24,'generic_degree4_v11_boundary_quotient_upper_bound':0,'generic_conditional_candidate_length_upper_bound':24,'known_constructed_reduced_AS_points':12,'argument':'Each nonzero modular minor is reduction of a well-defined rational-function minor; hence generic characteristic-zero rank is at least the stated order. Degree4 quotient <=24; boundary quotient degree4=0, so v11 is nonzero everywhere and multiplication by v11 is surjective in all higher degrees. Projective scheme is finite with length<=24. Known12 points included.','limitations':['Conditional on three constructed-family linear equations; their necessity is not proved.','No exact count24 and no exclusion of additional candidates among the remaining length<=12.','Generic parameters only; all-closed AS classification, independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(R,ensure_ascii=False,indent=2)+'\n');print(R['status'],R['seconds'],flush=True)
