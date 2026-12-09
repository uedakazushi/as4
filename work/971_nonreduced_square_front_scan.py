import sys,os,json,time,resource,subprocess,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
ROOT=Path.cwd();folder=ROOT/'work/971_nonreduced_front_scan';folder.mkdir(exist_ok=True)
records=[]
for filename in('scalar_quarter_finite_three_complement_kernels.json','scalar_quarter_finite_three_containing_kernels.json'):records+=json.loads((ROOT/'research_inputs'/filename).read_text())
excluded={'double3_lambda001','double3_lambda010','curv3_lambda100','curv3_flag_b_eps0','curv3_flag_b_eps1','curv3_flag_c'}
names=[r['name']for r in records if not r['name'].startswith(('simple3','fat3'))and r['name']not in excluded];assert len(names)==14
jobs=[];models=[]
for name in names:
    D=build_model(False,name);front=square_growth_front(D);models.append({'name':name,'front_rank':front['rank'],'forms':list(map(str,front['forms']))});print('PREP',name,'FRONT_RANK',front['rank'],flush=True)
    R=D['ring'];v=D['variables']
    for case in front['cases']:
        su={j:R.from_expr(co)for j,co in case['substitutions'].items()}
        def sub(pp):
            for j,co in su.items():pp=pp.compose(v[j],co)
            return pp
        polys={}
        for pp in D['generators']:
            q=sub(pp)
            if q:q=q.monic();polys[tuple(q.terms())]=q
        pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h'];prefix=name+'_'+case['name'];path=folder/(prefix+'.sing');script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in polys.values())+',h*('+str(pf).replace('**','^')+')-1;\nideal G=slimgb(J);int ISUNIT=0;if(size(G)==1){if(G[1]==1){ISUNIT=1;}}print("UNIT");ISUNIT;print("DIM");dim(G);print("SIZE");size(G);if(size(G)<=500){write("'+str(folder/(prefix+'_basis.txt'))+'",string(G));}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("SQUARE_FRONT_SCAN_COMPLETED");quit;\n';path.write_text(script);jobs.append({'model':name,'case':case['name'],'source':str(path),'substitutions':{str(j):str(co)for j,co in case['substitutions'].items()},'script_sha256':hashlib.sha256(script.encode()).hexdigest()})
(folder/'models.json').write_text(json.dumps(models,indent=2)+'\n');reports=[];env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
def run(job):
    start=time.monotonic()
    try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',job['source']],capture_output=True,text=True,env=env,preexec_fn=limit,timeout=55);out=r.stdout;err=r.stderr;rc=r.returncode
    except subprocess.TimeoutExpired as e:out=(e.stdout or b'').decode(errors='replace')if isinstance(e.stdout,bytes)else(e.stdout or'');err='TIMEOUT';rc=124
    status='UNIT'if'UNIT\n1'in out else'PROPER'
    if rc!=0 or err.strip()or'SQUARE_FRONT_SCAN_COMPLETED'not in out or any(line.lstrip().startswith('?')for line in out.splitlines()):status='TIMEOUT'if rc==124 else'FAIL'
    prefix=job['model']+'_'+job['case'];(folder/(prefix+'.stdout')).write_text(out+'\nSTDERR\n'+err);return dict(job,status=status,seconds=round(time.monotonic()-start,2),returncode=rc)
print('TOTAL_JOBS',len(jobs),flush=True)
with ThreadPoolExecutor(max_workers=4)as pool:
    for future in as_completed([pool.submit(run,job)for job in jobs]):
        report=future.result();reports.append(report);print(report['status'],report['model'],report['case'],report['seconds'],flush=True);(folder/'manifest.json').write_text(json.dumps({'scope':'Exploratory ordered square-quotient front scans;no model excluded unless every front is strictly certified unit.','total':len(jobs),'completed':len(reports),'reports':reports},indent=2)+'\n')
print('FRONT_SCAN_FINISHED',flush=True)
