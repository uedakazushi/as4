"""Finite-only diagnostic for C3-fixed original candidates at n0,T2.

120s/2GiB;oneproper place p103,t38;only4 coefficient variables,
two affine projective charts. No AS or charzero conclusion from this probe.
"""
import functools,itertools,json,os,resource,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_original_finite_source import source


def run(weight):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p=103;t=38;raw,targets,mons,_=source(p,0,t);weights=[0,2,2,1,0,1,1,0,2,2,1,0];keep=[j for j,w in enumerate(weights)if w==weight];B=nmod_mpoly_ctx.get(('x0','x1','x2','x3'),p);x=B.gens();zero=B.constant(0)
    def restrict(dd,divide=False):
        out={}
        for m,c in dd.items():
            m=list(map(int,m))
            if divide:m[0]-=2
            assert min(m)>=0
            if any(m[j]for j in range(12)if j not in keep):continue
            a=[m[j]for j in keep];key=tuple(a);out[key]=(out.get(key,0)+int(c))%p
        return B.from_dict(out)
    Q=[restrict(raw[78*j],True)for j in range(15)];Pf=[restrict(q)for q in raw[1170:]];D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def par(text):
        return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(t,int(m[2]),p)for m,c in fmpq_mpoly(text,pc).to_dict().items()if not m[0]and not m[1])%p
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((par(row[k])*x[a]for a,k in enumerate(keep)),zero);C[j][i]=-C[i][j]
    @functools.cache
    def pf(ix):
        if not ix:return B.constant(1)
        return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    P=pf(tuple(range(6)));q=[s for s in Q if s];qmons=[tuple(w.count(j)for j in range(4))for w in itertools.combinations_with_replacement(range(4),2)];qm=[a.to_dict()for a in Q];print('T2_FIXED_WEIGHT_QUADRICS',weight,list(map(str,q)),'rank',nmod_mat([[int(a.get(m,0))for m in qmons]for a in qm],p).rank(),'P',str(P),flush=True);folder=ROOT/('work/first_I_diagonal_n_zero_T2_corrected_fixed_weight'+str(weight));folder.mkdir(exist_ok=True);paths=[]
    for chart,index in[('x0',0),('x1',1),('x2',2),('x3',3)]:
        values=list(x);values[index]=B.constant(1);polys={str(q.compose(*values))for q in Q+Pf if q.compose(*values)};vars=','.join('x'+str(j)for j in range(4)if j!=index)+',z';code='ring r=103,('+vars+'),dp;\nideal I='+','.join(sorted(polys))+',z*('+str(P.compose(*values))+')-1;\nideal G=std(I);\nprint("'+chart+'");\nprint(dim(G));\nprint(vdim(G));\nprint(G);\nexit;\n';path=folder/(chart+'.sing');path.write_text(code);paths.append(path)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    for path in paths:
        with path.with_suffix('.out').open('w')as out:
            try:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','-q',str(path)],stdout=out,stderr=subprocess.STDOUT,env=env,timeout=30);print('FINITE_FIXED_WEIGHT_CHART',path.stem,'return',r.returncode,flush=True)
            except subprocess.TimeoutExpired:print('FINITE_FIXED_WEIGHT_CHART_STOP30',path.stem,flush=True)
    signal.alarm(0)

if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
