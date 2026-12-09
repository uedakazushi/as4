from pathlib import Path
import json,itertools,functools,subprocess,os,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();pz=pc.constant(0);po=pc.constant(1);L=[[fmpq_mpoly(s,pc).compose(pz,pz,t)for s in row]for row in D['linear_rows']];free=[0,1,3,4,5,6,8,9,11];C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('a','zzvar'));g=C.gens();v=g[:12];a,z=g[12:];zero=C.constant(0);one=C.constant(1)
def lift(s):
 q=fmpq_mpoly(s,pc).compose(pz,pz,t);return C.from_dict({(0,)*12+(int(e[2]),0):c for e,c in q.to_dict().items()})
# Constant polynomial complement for L0,L2: full 3L kernel plus z*e2.
sub=[v[j]if j in free else zero for j in range(12)];delta=one-a*a;rest=sum((lift(D['linear_rows'][0][j])*v[j]for j in free if j!=0),zero);sub[7]=-(delta*v[0]+rest)/4;sub[0]=v[0]-2*sub[7];sub[2]=-fmpq(3,2)*sum((lift(D['linear_rows'][1][j])*sub[j]for j in range(12)if j!=2),zero)+z;sub[10]=-sum((lift(D['linear_rows'][2][j])*sub[j]for j in range(12)if j!=10),zero)
for j in [0,2]:assert not sum((lift(D['linear_rows'][j][k])*sub[k]for k in range(12)),zero)
assert sum((lift(D['linear_rows'][1][k])*sub[k]for k in range(12)),zero)==fmpq(2,3)*z
CC=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((lift(ss)*sub[k]for k,ss in enumerate(row)if ss!='0'),zero);CC[i][j]=q;CC[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[]
for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]:
 q=zero
 for e,c in fmpq_mpoly(ss,src).to_dict().items():
  if e[12]or e[13]:continue
  tm=C.constant(c)*a**int(e[14])
  for j,n in enumerate(e[:12]):
   if n:tm*=sub[j]**int(n)
  q+=tm
 Q.append(q)
Pf=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)))
def reduce_a(q):
 dd={}
 for e,c in q.to_dict().items():
  ee=list(map(int,e));c*=2**(ee[12]//2);ee[12]%=2;ee=tuple(ee);dd[ee]=dd.get(ee,fmpq(0))+c
 return C.from_dict(dd)
eq=[reduce_a(q)for q in Q+Pf+[P-1]];stem='work/4012_critical_t_axis';script=['ring r=(0,a),(zzvar,v0,v5,v9,v1,v3,v4,v6,v8,v11,zi),dp;','minpoly=a^2-2;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in eq)+',zi*zzvar-1;','print("CRITICAL_T2_ORIGINAL_PONE_L1_NONZERO_BEGIN");','ideal G=std(I);','if(size(G)==1&&G[1]==1){print("CRITICAL_T2_UNIT_IDEAL");}','print("CRITICAL_DIM="+string(dim(G)));','print("CRITICAL_LENGTH="+string(vdim(G)));','print("CRITICAL_DONE");','quit;'];Path(stem+'.sing').write_text('\n'.join(script)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';print('CRITICAL_INPUT_READY',time.monotonic()-st,flush=True)
try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',stem+'.sing'],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60);out=r.stdout;status='STRICT_PASS'if r.returncode==0 and'?'not in out and'error'not in out.lower()and'CRITICAL_DONE'in out else'REJECTED'
except subprocess.TimeoutExpired as e:status='TIMEOUT';out=(e.stdout or b'').decode()if isinstance(e.stdout,bytes)else(e.stdout or'')
rep={'status':status,'unit_ideal_proved':status=='STRICT_PASS'and'CRITICAL_T2_UNIT_IDEAL'in out,'scope':'ExactQQ(a),a2=2 ORIGINALPunit projective candidates after alreadyproved L0,L2; P=1 normalization,noV11chart. L1nonzero saturation.','output':out,'seconds':time.monotonic()-st};Path(stem+'_report.json').write_text(json.dumps(rep,indent=2)+'\n');Path(stem+'_output.txt').write_text(out);print(rep,flush=True)
