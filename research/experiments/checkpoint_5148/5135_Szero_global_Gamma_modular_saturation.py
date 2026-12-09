from pathlib import Path
import sympy as S,json,itertools,functools,time,subprocess,os,resource
st=time.monotonic();data=json.load(open('work/5133_global_Szero_chart_polynomial_setup.json'));names=['A','B','C','D','f','j','p','x','y'];symbols=S.symbols(' '.join(names));loc=dict(zip(names,symbols));cm=[[S.sympify(q,locals=loc)for q in row]for row in data['C']]
@functools.cache
def pf(ix):
 if not ix:return S.Integer(1)
 return S.expand(sum((-1)**(j+1)*cm[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
Q=[S.sympify(q,locals=loc)for q in data['Q15']];P=S.sympify(data['P'],locals=loc);G=S.sympify(data['Gamma'],locals=loc)
polys=Q+[pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2)]+[G,P]
texts=[]
for expr in polys:
 pp=S.Poly(S.expand(expr),*symbols,domain=S.QQ);den,pp=pp.clear_denoms();text=S.sstr(pp.as_expr()).replace('**','^');assert'('not in text and')'not in text and'/'not in text;assert S.Poly(S.sympify(text.replace('^','**'),locals=loc),*symbols,domain=S.QQ)==pp;texts.append(text)
base=Path('work/5135_Szero_Gamma_full_Q15_15Pf_satP');base.with_suffix('.in').write_text(','.join(names)+'\n65537\n'+',\n'.join(texts)+'\n');print('EXACT_EXPANDED_INPUT_READY',len(texts),sum(len(s)for s in texts),time.monotonic()-st,flush=True)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu');cmd=['work/msolve_runtime/root/usr/bin/msolve','-f',str(base.with_suffix('.in')),'-o',str(base.with_suffix('.out')),'-t','1','-v','2','-g','2','-l','2','-S','-e','7']
def limit():resource.setrlimit(resource.RLIMIT_AS,(1024**3,1024**3))
try:
 rr=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(rr.stdout);base.with_suffix('.stderr').write_text(rr.stderr);print('MODULAR_SATURATION_EXIT',rr.returncode,time.monotonic()-st,rr.stdout[-1500:],rr.stderr[-800:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('MODULAR_SATURATION_TIMEOUT_45S',time.monotonic()-st,flush=True)
