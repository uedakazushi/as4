"""Actual weight-two original source at n0,t^2=2 over QQ[t]/(t^2-2).

120s/2GiB;four coefficient variables,fielddegree2,parameterdegree<=1.
The rank6/Punit Schur equations are16actual3minors andone4Pf.No AS
conclusion follows just from a coefficient-scheme Groebner computation.
"""
import functools,itertools,json,os,resource,signal,subprocess,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def construct():
    B=fmpq_mpoly_ctx.get(('x0','x1','x2','x3','s'));x0,x1,x2,x3,s=B.gens();x=[x0,x1,x2,x3];zero=B.constant(0);one=B.constant(1);keep=[1,2,8,9];pc=fmpq_mpoly_ctx.get(('x','y','t'));old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json')
    def red(q):
        dd={}
        for m,c in q.to_dict().items():a=list(map(int,m));e=a[4];a[4]%=2;key=tuple(a);dd[key]=dd.get(key,fmpq(0))+c*2**(e//2)
        return B.from_dict(dd)
    values=[zero]*12
    for j,k in enumerate(keep):values[k]=x[j]
    C=[[zero]*12 for _ in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=red(sum((fmpq_mpoly(text,pc).compose(zero,zero,s)*v for text,v in zip(row,values)),zero));C[j][i]=-C[i][j]
    Q=[red(fmpq_mpoly(text,old).compose(*(values+[zero,zero,s])))for text in qd['known_six_quadrics']+[q['quadric']for q in qd['records']]+[qd['reflected_quadric']]]
    fw=[2,1,0,0,2,1,2,2,1,1,0,0];groups=[[j for j,w in enumerate(fw)if w==a]for a in range(3)];assert all(not C[i][j]for i in range(12)for j in range(12)if(fw[i]+fw[j])%3!=2);A=[[C[i][j]for j in groups[2]]for i in groups[0]];D1=[[C[i][j]for j in groups[1]]for i in groups[1]]
    def determinant(M):return red(sum(((-1)**sum(p[i]>p[j]for i in range(len(p))for j in range(i+1,len(p)))*functools.reduce(lambda a,b:red(a*b),(M[i][p[i]]for i in range(len(p))),one)for p in itertools.permutations(range(len(M)))),zero))
    cubics=[determinant([[A[i][j]for j in cc]for i in rr])for rr in itertools.combinations(range(4),3)for cc in itertools.combinations(range(4),3)];quad=red(D1[0][1]*D1[2][3]-D1[0][2]*D1[1][3]+D1[0][3]*D1[1][2])
    @functools.cache
    def pf(ix):
        if not ix:return one
        return red(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero))
    P=pf(tuple(range(6)));assert P;return B,C,Q,cubics,quad,P


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,C,Q,cubics,quad,P=construct();x0,x1,x2,x3,s=B.gens();folder=ROOT/'work/first_I_diagonal_n_zero_T2_exact_fixed_source';folder.mkdir(exist_ok=True);paths=[]
    for label,value in[('x0_one',1),('x0_zero',0)]:
        vals=[B.constant(value),x1,x2,x3,s];src=[q.compose(*vals)for q in Q+cubics+[quad]];pp=P.compose(*vals);text=lambda q:str(q).replace('**','^');code='ring r=(0,s),(x1,x2,x3,z),dp;\nminpoly=s^2-2;\noption(redSB);\nideal I='+','.join(text(q)for q in src if q)+',z*('+text(pp)+')-1;\nideal G=std(I);\nprint("'+label+'");\nprint(dim(G));\nprint(vdim(G));\nprint(G);\nmatrix Tr=lift(I,G);\nprint("POSITIVE_LIFT_MATRIX");\nprint(Tr);\nexit;\n';path=folder/(label+'.sing');path.write_text(code);paths.append(path)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    for path in paths:
        with path.with_suffix('.out').open('w')as out:
            try:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','-q',str(path)],stdout=out,stderr=subprocess.STDOUT,env=env,timeout=45);print('EXACT_T2_FIXED_SOURCE',path.stem,'return',r.returncode,'seconds',time.monotonic()-start,flush=True)
            except subprocess.TimeoutExpired:print('EXACT_T2_FIXED_SOURCE_STOP45',path.stem,flush=True)
    signal.alarm(0)

if __name__=='__main__':run()
