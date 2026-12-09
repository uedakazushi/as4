import sys,json,os,subprocess,resource,re
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
folder=Path('work/971_nonreduced_front_scan');M=json.loads((folder/'manifest.json').read_text());jobs=[r for r in M['reports']if r['status']=='PROPER'and r['model'].startswith('double3_flag')];records=[];cache={}
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
for job in jobs:
 name=job['model'];case_name=job['case']
 if name not in cache:
  D=build_model(True,name);S=D['matrix'][:6,:6];Q=s.zeros(6)
  for i in range(6):
   for j in range(i+1,6):
    a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
  assert(S*Q-D['pfaffian'].as_expr()*s.eye(6)).applyfunc(s.expand)==s.zeros(6)
  squares=[j for j in range(6)if s.Matrix(4,4,D['frame'][:,j]).rank()==1];cache[name]=(D,Q,squares,square_growth_front(D))
 D,Q,squares,front=cache[name];v=D['symbols'];h=s.Symbol('h');case=next(c for c in front['cases']if c['name']==case_name);su={v[j]:co for j,co in case['substitutions'].items()};G=(folder/(name+'_'+case_name+'_basis.txt')).read_text().strip()
 def fmt(pp):
  terms=[]
  for mon,co in s.Poly(pp,*v,h,domain=s.QQ).terms():
   word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
  return '+'.join(terms).replace('+-','-')or'0'
 for j in squares:
  targets=(D['matrix'][6:,:6]*Q[:,j]).subs(su,simultaneous=True).applyfunc(s.expand);prefix=name+'_'+case_name+'_q'+str(j);path=Path('work/978_'+prefix+'.sing');remainders='work/978_'+prefix+'_remainders.txt';source='ring r=0,('+','.join(map(str,v))+',h),dp;\nideal G=std(ideal('+G+'));if(reduce(poly(1),G)!=1){ERROR("Proper control");}ideal T='+','.join(fmt(pp)for pp in targets)+';ideal RED=reduce(T,G);print("COUNT");size(RED);write("'+remainders+'",string(RED));print("GUIDANCE_DONE");quit;\n';path.write_text(source);result=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=30,preexec_fn=limit);assert result.returncode==0 and not result.stderr.strip()and'GUIDANCE_DONE'in result.stdout and not any(line.lstrip().startswith('?')for line in result.stdout.splitlines());count=int(re.search(r'COUNT\s+(\d+)',result.stdout).group(1));record={'model':name,'case':case_name,'symmetric_column':j,'all_six_square_targets_zero_mod_cached_G':count==0,'nonzero_remainders':count,'scope':'Guidance only;primitive exact replay required before any exclusion.'};records.append(record);print(record,flush=True)
Path('work/978_square_guidance_report.json').write_text(json.dumps(records,indent=2)+'\n')
