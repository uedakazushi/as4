from pathlib import Path
import json,functools,itertools,subprocess,os,time,sys
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();mode=sys.argv[1]if len(sys.argv)>1 else'std';assert mode in['std','slimgb'];F=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());K=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel_certificate.json').read_text());Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));px,py,pt=pc.gens();zz=pc.constant(0);oo=pc.constant(1);L=[[fmpq_mpoly(c,pc)for c in row]for row in F['linear_rows']];B=[[fmpq_mpoly(c,pc)for c in row]for row in K['polynomial_kernel_basis_B']];T=[[fmpq_mpoly(c,pc)for c in row]for row in K['inverse_coordinate_matrix_T']];Rp=[[c/4 for c in L[0]],[(px*a+3*b)/2 for a,b in zip(L[0],L[1])],L[2]];Gp=[[zz]*3 for _ in range(12)];Gp[0][0]=pc.constant(-2);Gp[7][0]=oo;Gp[2][1]=oo;Gp[10][2]=oo
def mm(A,B):return[[sum((a*B[k][j]for k,a in enumerate(row)),zz)for j in range(len(B[0]))]for row in A]
assert mm(Rp,Gp)==[[oo if i==j else zz for j in range(3)]for i in range(3)];assert not any(c for row in mm(Rp,B)for c in row);BT=mm(B,T);GR=mm(Gp,Rp);assert all(BT[i][j]+GR[i][j]==(oo if i==j else zz)for i in range(12)for j in range(12))
ctx=fmpq_mpoly_ctx.get(('z0','z1','z2')+tuple('u'+str(j)for j in range(9))+('x','y','t'));g=ctx.gens();z=g[:3];u=g[3:12];x,y,t=g[12:];zero=ctx.constant(0);one=ctx.constant(1);uv=list(u);uv[8]=one
v=[sum((c.compose(x,y,t)*uv[j]for j,c in enumerate(row)),zero)+sum((c.compose(x,y,t)*z[j]for j,c in enumerate(Gp[i])),zero)for i,row in enumerate(B)];C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(F['global_kernel_numerator'],itertools.combinations(range(12),2)):
 a=sum((fmpq_mpoly(c,pc).compose(x,y,t)*v[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=a;C[j][i]=-a
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
orig=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[fmpq_mpoly(c,orig).compose(*v,x,y,t)for c in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];Pf=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];P=pf(tuple(range(6)));lines=['ring r=(0,x,y,t),(z0,z1,z2,u0,u4,u7,u1,u2,u3,u5,u6,zp),dp;','short=0;','option(redSB);','option(prot);','ideal I='+','.join(str(q)for q in Q+Pf if q)+',zp*('+str(P)+')-1;','ideal G='+mode+'(I);','print("SPLIT_ORIGINAL_DIM="+string(dim(G)));','print("SPLIT_ORIGINAL_LENGTH="+string(vdim(G)));']
for j in range(3):lines+=['print("SPLIT_ORIGINAL_Z'+str(j)+'");','reduce(z'+str(j)+',G);']
lines+=['print("SPLIT_ORIGINAL_DONE");','quit;'];stem='work/3939_split_original_'+mode;Path(stem+'.sing').write_text('\n'.join(lines)+'\n');print('SPLIT_ORIGINAL_V11_CHART_INPUT_READY',mode,time.monotonic()-st,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',stem+'.sing'],env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=45);out=run.stdout;status='STRICT_PASS'if run.returncode==0 and'?'not in out and'error'not in out.lower()and'SPLIT_ORIGINAL_DONE'in out else'REJECTED_OUTPUT'
except subprocess.TimeoutExpired as e:status='TIMEOUT';out=(e.stdout or b'').decode()if isinstance(e.stdout,bytes)else(e.stdout or'')
Path(stem+'_output.txt').write_text(out);Path(stem+'_report.json').write_text(json.dumps({'scope':'UNCONDITIONAL 3L (z variables not setzero), generic originalPunit/V11nonzerochart only. Exact polynomial split, NO V11boundary claim.','mode':mode,'status':status,'output':out,'seconds':time.monotonic()-st},indent=2)+'\n');print(status,mode,time.monotonic()-st,out[-1500:],flush=True)
