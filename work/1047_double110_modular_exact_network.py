import sys,os,json,time,resource,subprocess,hashlib,signal
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
ROOT=Path.cwd();folder=ROOT/'work/1047_double110_modular_exact_network';folder.mkdir(exist_ok=True)
jobs=[];models=[]
D=build_model(False,'double3_lambda110');R=D['ring'];v=D['variables'];off=(0,3,4,5,14,8);cases=[]
for k,index in enumerate(off):cases.append({'name':'off'+str(index),'substitutions':{1:1,**{j:0 for j in off[:k]},index:1}})
cases=cases[:3]
for case in cases:
    name='double3_lambda110'
    su={j:R.from_expr(__import__("sympy").sympify(co))for j,co in case['substitutions'].items()}
    def sub(pp):
        for j,co in su.items():pp=pp.compose(v[j],co)
        return pp
    polys={}
    for pp in D['generators']:
        q=sub(pp)
        if q:q=q.monic();polys[tuple(q.terms())]=q
    pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];prefix=name+'_'+case['name'];path=folder/(prefix+'.sing');script='LIB "modstd.lib";ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in polys.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=modGB("slimgb",J,1);int ISUNIT=0;if(size(G)==1){if(G[1]==1){ISUNIT=1;}}print("UNIT");ISUNIT;print("DIM");dim(G);print("SIZE");size(G);if(size(G)<=500){write("'+str(folder/(prefix+'_basis.txt'))+'",string(G));}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("SQUARE_FRONT_SCAN_COMPLETED");quit;\n';path.write_text(script);jobs.append({'model':name,'case':case['name'],'source':str(path),'substitutions':{str(j):str(co)for j,co in case['substitutions'].items()},'script_sha256':hashlib.sha256(script.encode()).hexdigest()})
(folder/'models.json').write_text(json.dumps(models,indent=2)+'\n');reports=[];env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
def run(job):
    start=time.monotonic()
    proc=subprocess.Popen(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','--threads=1','--flint-threads=1','-q',job['source']],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=env,preexec_fn=limit,start_new_session=True)
    try:out,err=proc.communicate(timeout=120);rc=proc.returncode
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid,signal.SIGKILL);out,err=proc.communicate();err+='TIMEOUT';rc=124
    status='UNIT'if'UNIT\n1'in out else'PROPER'
    if rc!=0 or err.strip()or'SQUARE_FRONT_SCAN_COMPLETED'not in out or any(line.lstrip().startswith('?')for line in out.splitlines()):status='TIMEOUT'if rc==124 else'FAIL'
    prefix=job['model']+'_'+job['case'];(folder/(prefix+'.stdout')).write_text(out+'\nSTDERR\n'+err);return dict(job,status=status,seconds=round(time.monotonic()-start,2),returncode=rc)
print('TOTAL_JOBS',len(jobs),flush=True)
with ThreadPoolExecutor(max_workers=3)as pool:
    for future in as_completed([pool.submit(run,job)for job in jobs]):
        report=future.result();reports.append(report);print(report['status'],report['model'],report['case'],report['seconds'],flush=True);(folder/'manifest.json').write_text(json.dumps({'scope':'Exploratory ordered square-quotient front scans;no model excluded unless every front is strictly certified unit.','total':len(jobs),'completed':len(reports),'reports':reports},indent=2)+'\n')
print('FRONT_SCAN_FINISHED',flush=True)
