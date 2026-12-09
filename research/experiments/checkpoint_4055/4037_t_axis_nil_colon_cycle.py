from pathlib import Path
import json,itertools,subprocess,os,time
from flint import nmod_mat,nmod_mpoly_ctx
st=time.monotonic();D=json.load(open('work/4035_t_axis_GF_point_scheme_input.json'));p=D['p'];R=[r[:6]for r in D['R']];ii=D['i'];iv2=pow(2,-1,p)
def null(rows,n):
 A,rank=nmod_mat(rows,p).rref();pivs=[next(j for j in range(n)if A[i,j])for i in range(rank)];out=[]
 for j in range(n):
  if j in pivs:continue
  v=[0]*n;v[j]=1
  for i,k in enumerate(pivs):v[k]=-int(A[i,j])%p
  assert all(sum(a*b for a,b in zip(v,row))%p==0 for row in rows);out.append(v)
 return out
rp=(-3+244)*iv2%p;rm=(-3-244)*iv2%p;up=[0,1,rp,0];um=[0,1,rm,0]
def mult(v):return[[sum(R[4*i+j][col]*v[j]for j in range(4))%p for i in range(4)]for col in range(6)]
mu=mult(up);ann=null(list(map(list,zip(*mu))),6);assert len(ann)==3
constraints=[[sum(v[col]*sum(R[4*i+k][col]*um[i]for i in range(4))for col in range(6))%p for k in range(4)]for v in ann]
plane=null(constraints,4);assert len(plane)==3 and all(not row[1]and not row[2]for row in constraints)
rr=next(row for row in constraints if row[3]);rho=-rr[0]*pow(rr[3],-1,p)%p;assert all((row[0]+rho*row[3])%p==0 for row in constraints)
ctx=nmod_mpoly_ctx.get(('b','c'),p,ordering='lex');b,c=ctx.gens();vs=[ctx.constant(1),b,c,ctx.constant(rho)];M=[[sum((R[4*i+j][col]*vs[j]for j in range(4)),ctx.constant(0))for i in range(4)]for col in range(6)]
def det(A):
 n=len(A);z=ctx.constant(0)
 for pm in itertools.permutations(range(n)):
  v=ctx.constant((-1)**sum(pm[i]>pm[j]for i in range(n)for j in range(i+1,n))%p)
  for i,j in enumerate(pm):v*=A[i][j]
  z+=v
 return z
qs=[det([M[j]for j in rows])for rows in itertools.combinations(range(6),4)];sing='ring r='+str(p)+',(b,c),lp;\nshort=0;\nideal I='+','.join(str(q)for q in qs if q)+';\nideal G=std(I);\nprint(G);\nprint("LENGTH="+string(vdim(G)));\nprint("GF_COLON_CYCLE_DONE");\nquit;\n';path=Path('work/4037_t_axis_nil_colon_cycle.sing');path.write_text(sing)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=45);assert run.returncode==0 and'?'not in run.stdout and'GF_COLON_CYCLE_DONE'in run.stdout
print('GF_ONLY',p,'nilpoints',up,um,'colonplane d=',rho,'a',flush=True);print(run.stdout,flush=True)
# Enumerate common zeros via the low degree equations; GF discovery only.
points=[]
for cm in range(p):
 pol=[q.subs({1:cm})for q in qs if q]
 g=None
 for q in pol:
  if not q:continue
  g=q if g is None else g.gcd(q)
  if g.is_constant():break
 if g is None or g.is_constant():continue
 for bm in range(p):
  if not g(bm,cm):points.append([1,bm,cm,rho])
print('GF_PLANE_POINTS',points,flush=True)
report={'status':'GF_EXPLORATION_ONLY','p':p,'nilpoints':[up,um],'colonplane_d_over_a':rho,'point_candidates':points,'singular_log':run.stdout,'seconds':time.monotonic()-st};Path('work/4037_t_axis_nil_colon_cycle.json').write_text(json.dumps(report,indent=2)+'\n')
