import sys,os,json,time,resource,subprocess,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
ROOT=Path.cwd();folder=ROOT/'work/1146_simple_full_rabinowitsch_scan';folder.mkdir(exist_ok=True)
jobs=[];models=[]
import sympy as s
for name in('simple3_flag_full',):
 D=build_model(False,name);R=D['ring'];v=D['variables']
 cases=[{'name':'off2_sat_linear','substitutions':{0:1,2:1},'invert':'v1-v6-1'},{'name':'off2_sat_v7','substitutions':{0:1,2:1},'invert':'v7^2-1'},
 {'name':'off2_v7plus','substitutions':{0:1,2:1,7:1}},{'name':'off2_v7minus','substitutions':{0:1,2:1,7:-1}},
 {'name':'off2_branch1','substitutions':{0:1,2:1,7:1,10:s.Rational(1,2)}},{'name':'off2_branch2','substitutions':{0:1,2:1,7:-1,10:-s.Rational(1,2)}},{'name':'off2_branch3','substitutions':{0:1,2:1,7:-1,10:s.Rational(3,2)}},
 {'name':'off3_sat_v6','substitutions':{0:1,2:0,3:1},'invert':'v6+1'},{'name':'off3_v6minus','substitutions':{0:1,2:0,3:1,6:-1}}]
 for case in cases:
  su={j:R.from_expr(__import__("sympy").sympify(co))for j,co in case['substitutions'].items()}
  def sub(pp):
      for j,co in su.items():pp=pp.compose(v[j],co)
      return pp
  polys={}
  for pp in D['bordered_generators']:
      q=sub(pp)
      if q:q=q.monic();polys[tuple(q.terms())]=q
  pf=sub(D['pfaffian']);variables=[str(var)for j,var in enumerate(v)if j not in su]+['h']+(['q']if'invert'in case else[]);prefix=name+'_'+case['name'];path=folder/(prefix+'.sing');script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in polys.values())+',h*('+str(pf).replace('**','^')+')-1'+(',q*('+case['invert']+')-1'if'invert'in case else'')+';\nideal G=slimgb(J);int ISUNIT=0;if(size(G)==1){if(G[1]==1){ISUNIT=1;}}print("UNIT");ISUNIT;print("DIM");dim(G);print("SIZE");size(G);if(size(G)<=500){write("'+str(folder/(prefix+'_basis.txt'))+'",string(G));}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("SQUARE_FRONT_SCAN_COMPLETED");quit;\n';(folder/(prefix+'_basis.txt')).unlink(missing_ok=True);path.write_text(script);jobs.append({'model':name,'case':case['name'],'source':str(path),'substitutions':{str(j):str(co)for j,co in case['substitutions'].items()},'script_sha256':hashlib.sha256(script.encode()).hexdigest()})
(folder/'models.json').write_text(json.dumps(models,indent=2)+'\n');reports=[];env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
def run(job):
    start=time.monotonic()
    try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',job['source']],capture_output=True,text=True,env=env,preexec_fn=limit,timeout=30);out=r.stdout;err=r.stderr;rc=r.returncode
    except subprocess.TimeoutExpired as e:out=(e.stdout or b'').decode(errors='replace')if isinstance(e.stdout,bytes)else(e.stdout or'');err='TIMEOUT';rc=124
    status='UNIT'if'UNIT\n1'in out else'PROPER'
    if rc!=0 or err.strip()or'SQUARE_FRONT_SCAN_COMPLETED'not in out or any(line.lstrip().startswith('?')for line in out.splitlines()):status='TIMEOUT'if rc==124 else'FAIL'
    prefix=job['model']+'_'+job['case'];(folder/(prefix+'.stdout')).write_text(out+'\nSTDERR\n'+err);return dict(job,status=status,seconds=round(time.monotonic()-start,2),returncode=rc)
print('TOTAL_JOBS',len(jobs),flush=True)
with ThreadPoolExecutor(max_workers=3)as pool:
    for future in as_completed([pool.submit(run,job)for job in jobs]):
        report=future.result();reports.append(report);print(report['status'],report['model'],report['case'],report['seconds'],flush=True);(folder/'manifest.json').write_text(json.dumps({'scope':'Exploratory ordered square-quotient front scans;no model excluded unless every front is strictly certified unit.','total':len(jobs),'completed':len(reports),'reports':reports},indent=2)+'\n')
print('FRONT_SCAN_FINISHED',flush=True)
