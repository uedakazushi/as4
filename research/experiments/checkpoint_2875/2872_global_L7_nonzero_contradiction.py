from pathlib import Path
import json,time,sys,itertools,sympy as s,os,subprocess
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);V=s.symbols('v0:11');j=json.loads(Path('work/2865_reduced_L7_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in j['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));g=nn['context'].gens();P=nn['SS']
def expr(poly):return s.Poly.from_dict({m:s.Rational(str(c))for m,c in poly.to_dict().items()},list(V)+[xi,eta],domain=s.QQ).as_expr()
original=[];generators=[]
for ix,poly in nn['sources']:
 if not poly:continue
 val=int(min(m[7]for m in poly.to_dict()))
 if val<2:continue
 divided=poly//g[7]**val;etapower=int(min(m[-1]for m in divided.to_dict()));divided=divided//g[-1]**etapower;pp=s.expand(expr(divided).subs(V[7],1));original.append({'indices':list(ix),'L7_power':val,'eta_power':etapower,'divided_polynomial':str(pp)});generators.append(pp)
assert len(generators)==15;target=s.expand(expr(P).subs(V[7],1));kk=s.factor(expr(nn['pfaffian']((3,4,5,7,9,11))));print('L7_CHART_PIVOT_BLOCK_PFAFFIAN',kk,'GENS',len(generators),time.monotonic()-start,flush=True)
def ser(co):
 terms=[]
 for mon,c in s.Poly(co,*(list(V)+[xi,eta]),domain=s.QQ).terms():
  factors=['('+str(c)+')']
  for vv,exponent in zip(list(V)+[xi,eta],mon):
   if exponent:factors.append('('+str(vv)+'^'+str(exponent)+')')
  terms.append('*'.join(factors))
 return '+'.join(terms)or'0'

base='ring R=0,(h,t,'+','.join('v'+str(k)for k in range(11)if k!=7)+',xi,eta),dp;short=0;option(redSB);\n';source=base+'ideal J='+','.join(map(ser,generators))+',h*('+ser(target)+')-1,t*eta-1;ideal G=slimgb(J);print("EXACT_GLOBAL_L7_NONZERO_CAS_READY");print(ncols(G));if(ncols(G)==1 && G[1]==1){print("EXACT_GLOBAL_L7_NONZERO_PUNIT_IMPOSSIBLE");}print(G);quit;\n';path=Path('work/2872_global_L7_nonzero_contradiction.sing');path.write_text(source);print('GLOBAL_QQ_L7_NONZERO_SOURCE_READY',path.stat().st_size,time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=90);good=rr.returncode==0 and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines())and'EXACT_GLOBAL_L7_NONZERO_PUNIT_IMPOSSIBLE'in rr.stdout.splitlines();out={'status':'PASS_GLOBAL_QQ_L7_NECESSITY'if good else'CAS_NOT_UNIT_OR_FAILURE','source':source,'returncode':rr.returncode,'output':rr.stdout,'stderr':rr.stderr,'Pfaffian_generators':original,'normalized_target_P':str(target),'pivot_block_Pfaffian':str(kk),'seconds':time.monotonic()-start};print('GLOBAL_QQ_L7_NONZERO_RESULT',rr.returncode,rr.stdout[-3000:],time.monotonic()-start,flush=True)
except subprocess.TimeoutExpired as exc:out={'status':'TIMEOUT_NO_GLOBAL_L7_NECESSITY_RESULT','timeout_seconds':90,'partial_stdout':str(exc.stdout),'source':source,'Pfaffian_generators':original,'seconds':time.monotonic()-start};print('GLOBAL_QQ_L7_NONZERO_TIMEOUT',time.monotonic()-start,flush=True)
Path('work/2872_global_L7_nonzero_contradiction.json').write_text(json.dumps(out,indent=2)+'\n')
