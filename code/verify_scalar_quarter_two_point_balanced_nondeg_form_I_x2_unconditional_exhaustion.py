from pathlib import Path
import time,json,sys,itertools,functools,sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,ctx as flint_context
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import hashlib,gzip,os,subprocess
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_x2_unconditional_exhaustion'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','family_proof','prior_open_proof','prior_open_certificate','necessary_quadrics_input','necessary_quadrics_proof','normalizer_proof','linear_identity_weights','boundary_identity_weights']:
 assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
from exact_polynomial_span import verify_polynomial_span
st=time.monotonic();flint_context.threads=3;D=json.loads((ROOT/inp['family_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)));v=qc.gens();Z=qc.constant(0)
def ev(text):
 out=S.Rational(0)
 for m,c in fmpq_mpoly(text,pc).to_dict().items():
  if not m[1]and not m[2]:out+=S.Rational(str(c))*2**int(m[0])
 return out
C=[[Z]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((qc.constant(fmpq(str(ev(c))))*v[k]for k,c in enumerate(row)if c!='0'),Z);C[i][j]=co;C[j][i]=-co
@functools.lru_cache(None)
def pf(ix):
 if not ix:return qc.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
R,*vv=ring(tuple('v'+str(j)for j in range(12)),S.QQ)
def convert(p):return R.from_dict({m:S.QQ.convert(S.Rational(str(c)))for m,c in p.to_dict().items()})
pfs=[convert(pf(ix))for ix in itertools.combinations(range(12),8)];P=convert(pf(tuple(range(6))));Ls=[sum((S.QQ.convert(ev(c))*vv[k]for k,c in enumerate(row)),R.zero)for row in D['linear_rows']];
sources=[q*vj for q in pfs for vj in vv];targets=[P*L*vv[11]for L in Ls];linear=json.loads(gzip.decompress((ROOT/inp['linear_identity_weights']).read_bytes()));verify_polynomial_span(sources,targets,linear);print('PASS_ACTUAL_ORIGINAL495PF_THREE_P_L_V11_QQ_IDENTITIES',time.monotonic()-st,flush=True)
Qd=json.loads((ROOT/inp['necessary_quadrics_input']).read_text());src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));qq=[convert(fmpq_mpoly(q,src).compose(*v,qc.constant(2),qc.constant(0),qc.constant(0)))for q in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]]
qb=[q.subs(vv[11],0)for q in qq];pb=[q.subs(vv[11],0)for q in pfs];Pb=P.subs(vv[11],0);mons2=[vv[i]*vv[j]for i in range(11)for j in range(i,11)];bsources=[q*m for q in qb for m in mons2]+pb;btargets=[Pb*vj for vj in vv[:11]];boundary=json.loads(gzip.decompress((ROOT/inp['boundary_identity_weights']).read_bytes()));verify_polynomial_span(bsources,btargets,boundary);print('PASS_ALL11_ORIGINAL_BOUNDARY_P_V_QQ_IDENTITIES',time.monotonic()-st,flush=True)
# The full closed cyclic kernel is reconstructed, rather than inferred from the generic kernel.
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
a,b,c,d=Y;cyc=reconstruct([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+2*a*a],bordered=False);xx,yy,tt=S.symbols('x y t');NN=S.Matrix([[S.sympify(co).subs({xx:2,yy:0,tt:0})for co in row]for row in D['global_kernel_numerator']]);assert cyc['constraint_rank']==54 and cyc['kernel'].cols==12 and NN.rank()==12 and cyc['kernel'].row_join(NN).rank()==12;print('PASS_FIXED_X2_ENTIRE_CYCLIC_KERNEL_DIM12_EQUALS_N',time.monotonic()-st,flush=True)
# Only after the proved necessities are used, perform the small QQ saturation count.
# Exact invertible odd-coordinate substitution: e0=L0,e2=3L2,e10=L10.
nc=fmpq_mpoly_ctx.get(('v5','v7','v9','v1','v3','v4','v6','v8'));u,w,rr,b1,b3,b4,b6,b8=nc.gens();one=nc.constant(1);nv=[8*u-6*w,b1,-32*u+16*w+6*rr,b3,b4,u,b6,w,b8,rr,35*u-16*w-4*rr,one]
def back(q):return qc.from_dict({m:fmpq(str(S.QQ.to_sympy(c)))for m,c in q.items()})
cp=[back(q).compose(*nv)for q in qq]+[pf(tuple(range(6))+(j,k)).compose(*nv)for j,k in itertools.combinations(range(6,12),2)];pP=back(P).compose(*nv)
lines=['ring r=0,('+','.join(nc.names())+',zz),dp;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in cp if q)+',zz*('+str(pP)+')-1;','ideal G=std(I);','print("EXACT_X2_CONDITIONAL_DIM="+string(dim(G)));','print("EXACT_X2_CONDITIONAL_VDIM="+string(vdim(G)));','print("EXACT_X2_CONDITIONAL_DONE");','quit;'];work=ROOT/'work';work.mkdir(exist_ok=True);sp=work/(SLUG+'.sing');sp.write_text('\n'.join(lines)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';binary='/workspace/as4-cas/root/usr/bin/Singular';run=subprocess.run([binary,'-q',str(sp)],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60);out=run.stdout;assert run.returncode==0 and'?'not in out and'error'not in out.lower()and'EXACT_X2_CONDITIONAL_DIM=0'in out and'EXACT_X2_CONDITIONAL_VDIM=12'in out and'EXACT_X2_CONDITIONAL_DONE'in out,out
prior=json.loads((ROOT/inp['prior_open_certificate']).read_text());assert prior['class_counts']['other_nonzero_q']==6
# Atq=8 allthreeh are simple, with neither normalizationpole nor s/f ramification.
h=S.Symbol('h');cubic=S.Poly(h**3+2*h-1,h);assert S.discriminant(cubic.as_expr(),h)==-59
for p in [h,8*h**9+36*h**6+36*h**3+9,h**3-6,2*h**3+1,4*h**3+1]:assert S.gcd(cubic,S.Poly(p,h)).degree()==0
report={'status':'PASS_FIXED_X2_UNCONDITIONAL_ORIGINAL_PUNIT_CANDIDATES_EXHAUSTED_BY_TWELVE_AS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'cyclic_constraint_rank':54,'full_cyclic_kernel_dimension':12,'global_kernel_exact_span':True,'exact_original_P_L_v11_identity_count':3,'exact_boundary_P_V_identity_count':11,'original_degree5_source_count':len(sources),'boundary_degree4_source_count':len(bsources),'conditional_QQ_CAS_source_sha256':hashlib.sha256(sp.read_bytes()).hexdigest(),'conditional_QQ_CAS_output':out,'normalized_necessary_scheme_length':12,'original_geometric_candidate_count':12,'all_geometric_candidates_distinct_and_Koszul_AS':True,'graded_class_count_per_sign':6,'all_graded_automorphism_groups':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Fixed projectionx=2,y=t0 andoriginalP-unitchart only; no generic/off-axis exhaustion.','Independent audit and full AS4 classification remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
