"""Finite function-field Schur charts of the true L0 coefficient source.

Two distinct projective charts,gamma=1 and gamma=0;each120s/2GiB.
Only15 Schur Pf8 generators suffice after actualP inversion.No char0 or
original threeL necessity is inferred from this finite function-field probe.
"""
import itertools,json,os,resource,subprocess,time
from first_I_diagonal_L_zero_polynomial_source import construct
from first_I_reflected_regular_points import ROOT


def prepare():
    B,Q,Pf,P,unused=construct();pos={ix:j for j,ix in enumerate(itertools.combinations(range(12),8))};indices=[pos[tuple(range(6))+ij]for ij in itertools.combinations(range(6,12),2)];folder=ROOT/'work/first_I_diagonal_L_zero_Schur_charts';folder.mkdir(exist_ok=True);u=B.gens();text=lambda q:str(q).replace('**','^');records=[]
    for gamma in[1,0]:
        vals=list(u);vals[8]=B.constant(gamma);source=[a.compose(*vals)for a in Q]+[Pf[j].compose(*vals)for j in indices];p=P.compose(*vals);header='ring r=(1009,s),(u0,u1,u2,u3,u4,u5,u6,u7,z),dp;\noption(redSB);\n';command=header+'ideal I='+','.join(text(q)for q in source)+',z*('+text(p)+')-1;\nideal G=std(I);\nprint("L0_SCHUR_GAMMA_'+str(gamma)+'");\nprint(size(G));\nprint(dim(G));\nprint(vdim(G));\nprint(G);\nideal allPf='+','.join(text(q.compose(*vals))for q in Pf)+';\nprint("ALL495_REMAINDER");\nprint(reduce(allPf,G));\nexit;\n';path=folder/('gamma'+str(gamma)+'.sing');path.write_text(command);records.append(path)
    return records


def run(path):
    start=time.monotonic();env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    with path.with_suffix('.out').open('w')as out:
        try:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','-q',str(path)],stdout=out,stderr=subprocess.STDOUT,env=env,timeout=120,preexec_fn=limits);report={'returncode':r.returncode,'no_charzero_or_original_threeL_claim':True}
        except subprocess.TimeoutExpired:report={'status':'DECLARED120_SECOND_SCHUR_CHART_STOP','no_charzero_or_original_threeL_claim':True}
    report['seconds']=time.monotonic()-start;path.with_suffix('.report.json').write_text(json.dumps(report,indent=2)+'\n');print(path.stem,report,flush=True);return report

if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(run,prepare()))
