from pathlib import Path
import json,itertools,functools,os,subprocess,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));Qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j)for j in range(9))+('tt',));u=ctx.gens()[:9];a=ctx.gens()[9];zero=ctx.constant(0);one=ctx.constant(1);free=[0,1,3,4,5,6,8,9,11]
def par(ss):return sum((c*a**int(m[2])for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[0]and not m[1]),zero)
L=[[par(c)for c in row]for row in D['linear_rows']];G=[[fmpq(0)]*3 for _ in range(12)];G[0][0]=fmpq(-1,2);G[7][0]=fmpq(1,4);G[2][1]=fmpq(3,2);G[10][2]=1
def plane(s,f,r):return[-2*s*a+(3-a*a)*f-a*r,3*s+2*a*f+r,(6-a*a)*f,-9*s-4*a*f-r,s,f,-7*s/2-a*f-r/2,s*a+(a*a-1)*f/2+a*r/2,7*s/2+2*a*f+r/2,s*a+(a*a/2+1)*f,-6*s*a+3*(1-a*a)*f-a*r,r]
blocks=[plane(*u[3*j:3*j+3])for j in range(3)];weights=[0,2,2,1,0,1,1,0,2,2,1,0];v=[blocks[w][j]for j,w in enumerate(weights)];assert all(not sum((c*vv for c,vv in zip(row,v)),zero)for row in L)
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((par(ss)*v[k]for k,ss in enumerate(row)if ss!='0'),zero);C[i][j]=q;C[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[]
for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:
 q=zero
 for m,c in fmpq_mpoly(ss,src).to_dict().items():
  if m[12]or m[13]:continue
  z=ctx.constant(c)*a**int(m[14])
  for j in range(12):
   if m[j]:z*=v[j]**int(m[j])
  q+=z
 Q.append(q)
P=pf(tuple(range(6)));polys=Q+[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]+[P-1];script='ring r=(0,tt),('+','.join('u'+str(j)for j in range(9))+'),dp;\nshort=0;\noption(redSB);\nideal I='+','.join(map(str,polys))+';\nideal G=slimgb(I);\nif(size(reduce(I,G))!=0){print("ERROR_SOURCE_REDUCTIONS");quit;}\nprint("EXACT_T_GENERIC_DIM="+string(dim(G)));\nprint("EXACT_T_GENERIC_LENGTH="+string(vdim(G)));\nprint("GB_SIZE="+string(size(G)));\nprint(G);\nprint("EXACT_T_GENERIC_DONE");quit;\n';path=Path('work/4071_t_block_original_Pone.sing');path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=90);print(run.stdout,run.stderr,flush=True);assert run.returncode==0 and'?'not in run.stdout and'error'not in run.stdout.lower()and'EXACT_T_GENERIC_DONE'in run.stdout;Path('work/4071_t_block_original_Pone.json').write_text(json.dumps({'status':'STRICT_EXACT_QQ_CAS_COMPLETE_NOT_YET_FORMAL_CLASSIFICATION','log':run.stdout,'seconds':time.monotonic()-st},indent=2)+'\n')
