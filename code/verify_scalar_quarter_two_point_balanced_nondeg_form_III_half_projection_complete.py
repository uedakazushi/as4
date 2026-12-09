"""Fresh CAS-free QQ proof of complete fixed-half candidate coverage."""
from pathlib import Path
import sys,json,gzip,time,hashlib,math,runpy
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
st=time.monotonic();ip=ROOT/'research_inputs'/'scalar_quarter_two_point_balanced_nondeg_form_III_half_projection_complete.json.gz';lit=json.loads(gzip.decompress(ip.read_bytes()))
for k in ['uniform_dependency','half_family_verifier','half_family_input','nonAS_proof','nonAS_input','nonAS_certificate']:assert hashlib.sha256((ROOT/lit[k]).read_bytes()).hexdigest()==lit[k+'_sha256']
done=runpy.run_path(str(ROOT/lit['half_family_verifier']));base=done['ns'];N=base['N'];frame=base['frame'];a,b,c,d=Y
fresh=reconstruct_unit_kernel([a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*c+a*a+a*c/2],(),());assert fresh['uniform_constraint_rank']==54 and fresh['kernel'].cols==12;assert fresh['kernel']*N[fresh['free_rows'],:]==N
Map=s.Matrix([[s.sympify(c)for c in row]for row in lit['original_compact_map']]);F=s.Matrix([[s.sympify(c)for c in row]for row in lit['frame_congruence']]);scalar=s.Rational(lit['common_scalar']);assert Map.det()!=0 and F.det()!=0 and scalar!=0;assert F[:6,6:]==s.zeros(6)and F[6:,:6]==s.zeros(6);NN=s.zeros(66,12)
for k in range(12):
 C=s.zeros(12)
 for co,(i,j)in zip(N*Map[:,k],PAIRS):C[i,j]=co;C[j,i]=-co
 CC=scalar*F*C*F.T
 for j,(a,b)in enumerate(PAIRS):NN[j,k]=CC[a,b]
nn=native_pfaffians(NN,(),());ctx=nn['context'];g=ctx.gens();assert len(lit['pf_scales'])==495 and all(fmpq(c)for c in lit['pf_scales']);rawpf=[p*fmpq(q)for (ix,p),q in zip(nn['sources'],lit['pf_scales'])];P=nn['SS']*fmpq(lit['P_scale']);assert fmpq(lit['P_scale']);den=math.lcm(*(int(c.denominator)for p in rawpf for c in p.to_dict().values()));intpf=[p*den for p in rawpf];forms=[]
for j,row in enumerate(lit['necessary_square_identities']):
 form=fmpq_mpoly(row['form'],ctx);forms.append(s.sympify(row['form']));weights=[(int(k),fmpq(c))for k,c in row['weights'].items()];LCD=math.lcm(*(int(c.denominator)for k,c in weights));ans=ctx.constant(0)
 for k,c in weights:ans+=intpf[k//12]*g[k%12]*int(c*LCD)
 assert ans==P*form*form*den*LCD,('failed_square_identity',j)
 print('PASS_FRESH_HALF_NECESSARY_SQUARE',j,len(weights),time.monotonic()-st,flush=True)
v=s.symbols('v0:12');L=s.Matrix([[s.diff(f,x)for x in v]for f in forms]);assert L.rank()==7;Z=s.Matrix([[s.sympify(c)for c in row]for row in lit['restricted_kernel_map']]);assert Z.shape==(12,5)and Z.rank()==5 and L*Map.inv()*Z==s.zeros(7,5);assert Z[lit['restricted_free_original_rows'],:]==s.eye(5);small=native_pfaffians(N*Z,(),());cctx=fmpq_mpoly_ctx.get(('v0','v1','v2','v3','v4','hh'),ordering='lex');cg=cctx.gens()
def embed(p):return cctx.from_dict({m+(0,):c for m,c in p.to_dict().items()})
pf15=[embed(p)for ix,p in small['sources']if tuple(ix[:6])==tuple(range(6))];PP=embed(small['SS']);assert len(pf15)==15;targets=[];cover_count=0
for record in lit['closed_cover']:
 chart=record['chart'];assert chart in ['one','zero'];sources=pf15+[cg[-1]*PP-1,cg[3]-1 if chart=='one'else cg[3]];rr=[]
 for text,weights in zip(record['targets'],record['identities']):
  expected=fmpq_mpoly(text,cctx);ans=sum((sources[int(r['source'])]*fmpq_mpoly(r['coefficient'].replace('**','^'),cctx)for r in weights),cctx.constant(0));assert ans==expected,('literal_cover_replay_failed',chart,text);rr.append(s.sympify(text.replace('^','**')));cover_count+=1
 if chart=='zero':assert rr==[1]
 else:targets=rr
print('PASS_FULL_NATIVE_QQ_COVER',cover_count,time.monotonic()-st,flush=True)
# Read the geometric cover directly from its literal equations.
v0,r,u,v3,t,hh=s.symbols('v0 v1 v2 v3 v4 hh');assert targets[0]==v3-1;assert targets[1]==2*v0+8*r-74*u+37*t+33;assert targets[2]==2*t*t+8*u-3*t-5;assert targets[3]==16*u*t+24*u-18*t-15
uof=(-2*t*t+3*t+5)/8;assert s.factor(targets[3].subs(u,uof))==-t*(2*t-1)*(2*t+1)
family_v=base['v'];rho=base['rho'];models=[s.Matrix([s.sympify(c)for c in row])for row in lit['nonAS_models']]
for value,rv,uu,ov,model in [(0,s.Rational(25,32),s.Rational(5,8),s.Rational(7,2),models[0]),(-s.Rational(1,2),s.Rational(7,8),s.Rational(3,8),s.Rational(25,8),models[1])]:
 assert Z*s.Matrix([ov,rv,uu,1,value])==model
 assert s.expand(targets[4].subs(t,value))!=0;assert s.cancel(targets[4].subs({t:value,u:uu,r:rv}))==0
assert Z*s.Matrix([2-4*rho,rho,s.Rational(3,4),1,s.Rational(1,2)])==family_v
cp=small['context'];sg=cp.gens();sub=[cp.constant(0),sg[1],cp.constant(fmpq(3,4)),cp.constant(1),cp.constant(fmpq(1,2))];sub[0]=2-4*sg[1];assert small['SS'].compose(*sub)==4*sg[1]-1
assert s.expand(targets[4].subs(t,s.Rational(1,2)))==-48*u+36
assert json.loads((ROOT/lit['nonAS_certificate']).read_text())['status']=='PASS_ENTIRE_RATIONAL_FAMILY_NONAS'
growth=json.loads((ROOT/lit['nonAS_input']).read_text());q=s.Symbol('q');assert models[0]==s.Matrix([s.sympify(c,locals={'q':q}).subs(q,s.Rational(1,2))for c in growth['v']])
# The same actual generator G sends the two nonAS models to one another.
G=done['G'];M=done['M'];CS=[]
for model in models:
 C=s.zeros(12)
 for co,(i,j)in zip(N*model,PAIRS):C[i,j]=co;C[j,i]=-co
 CS.append(C)
assert M*CS[0]*M.T==-CS[1]/4
report={'status':'PASS_ENTIRE_FORMIII_HALF_PROJECTION_COMPLETE_AS4_CLASSIFICATION','scope':lit['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fresh_original_full_cyclic_rank':54,'fresh_full_primitive_kernel_coefficients':792,'fresh_primitive_Pfaffians':495,'exact_necessary_linear_planes':7,'full_QQ_square_source_coefficients':sum(len(r['weights'])for r in lit['necessary_square_identities']),'CAS_free_native_cover_identities':cover_count,'v10_zero_chart':'unit ideal, no candidate','v10_one_geometric_cover':'rho-family(v11=1/2), two old nonAS points(v11=0,-1/2)','all_AS_objects_per_sign':'Precisely A_rho of formal629, rho!=1/4','all_isomorphisms':'rho_prime=rho or1/2-rho; gamma=(4rho-1)^2 in k*','all_graded_automorphism_groups':'Gm','opposite_scalar_sign':'Gaussian conjugation; scalar Nakayama signs distinct','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':lit['scope_limitations'],'seconds':time.monotonic()-st};(ROOT/'certificates'/'scalar_quarter_two_point_balanced_nondeg_form_III_half_projection_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
