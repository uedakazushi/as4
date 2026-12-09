import sys,json,sympy as s,time,os,subprocess,resource
from pathlib import Path
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from exact_msolve_input import write_msolve_input
name=sys.argv[1];u,z,y=s.symbols('u z yy');rec=json.loads(Path('work/1455_lambda3_onezero_curve_'+name+'_data.json').read_text());report=json.loads(Path('work/1456_lambda3_onezero_curve_'+name+'_hilbert_report.json').read_text());free=[s.Symbol(q)for q in rec['free']];K=s.QQ.frac_field(u);S,*sg=ring(free+[z],K);F,*_=ring(free+[z,y,u],s.QQ);loc={str(q):q for q in free+[u,z,y]};base=u*(u-1)*(u+1)*(u*u+1)
def clear(pp):
 den=K.field.ring.one
 for co in pp.values():den=den.lcm(co.denom)
 out=F.zero
 for mon,co in pp.items():
  num=co.numer*den.exquo(co.denom)
  for(ue,),val in num.items():out[tuple(mon)+(0,ue)]=out.get(tuple(mon)+(0,ue),s.QQ.zero)+val
 return out
polys=[clear(S.from_expr(s.sympify(text,locals=loc)))for text in rec['constraints']];P=S.from_expr(s.sympify(rec['P'],locals=loc));polys.append(clear(sg[-1]*P-S.one));polys.append(F.from_expr(y*base-1));targets=[clear(S.from_expr(var-s.sympify(report['odd_coordinates_over_scale'][str(var)],locals=loc)*z))for var in free]+[clear(S.from_expr(z*z-s.sympify(report['scale_squared'],locals=loc)))];stem='work/1566_lambda3_onezero_'+name+'_global_QQ';meta=write_msolve_input(stem+'.in',free+[z,y,u],[q.as_expr()for q in polys]);Path(stem+'_data.json').write_text(json.dumps({'scope':'WholeQQparameterbase;allsourcecoefficientdenominatorsareinvertedviau(u²-1)(u²+1);targetnecessityischeckedseparately','curve':name,'variables':list(map(str,free+[z,y,u])),'base':str(base),'inputs':[s.sstr(q.as_expr())for q in polys if q],'targets':[s.sstr(q.as_expr())for q in targets]},indent=2)+'\n');lines=Path(stem+'.in').read_text().splitlines();script='ring T=0,('+lines[0]+'),dp;ideal J='+'\n'.join(lines[2:])+';ideal G=slimgb(J);ideal TARGET='+','.join(s.sstr(q.as_expr()).replace('**','^')for q in targets)+';ideal RED=reduce(TARGET,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Targetnotnecessary");}}print("ONEZERO_GLOBAL_CANONICAL_COVER_PASS");dim(G);ncols(G);quit;';Path(stem+'.sing').write_text(script);print('ONEZERO_GLOBAL_INPUT_READY',name,meta,flush=True);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',stem+'.in','-o',stem+'.out','-t','1','-v','2','-g','2','-l','2','-c','0'],env=env,capture_output=True,text=True,timeout=90,preexec_fn=limit);Path(stem+'.stdout').write_text(rr.stdout);Path(stem+'.stderr').write_text(rr.stderr);print('ONEZERO_GLOBAL_MSOLVE_FINISHED',name,rr.returncode,'SECONDS',time.monotonic()-start,rr.stdout[-1000:],flush=True)
except subprocess.TimeoutExpired as ex:
 Path(stem+'.stdout').write_bytes(ex.stdout or b'');Path(stem+'.stderr').write_bytes(ex.stderr or b'');print('ONEZERO_GLOBAL_MSOLVE_TIMEOUT',name,flush=True)
