import json,subprocess,os,time
from pathlib import Path
import sympy as s
start=time.monotonic();x,r,z=s.symbols('x r z',real=True);local={'x':x,'r':r,'z':z,'I':s.I,'ii':s.I};raw=json.loads(Path('work/2769_surface_raw_cover.json').read_text());cases=[c for c in raw['saturations']if c.get('passed')and c['label'][0]=='ideal'];assert len(cases)==5;delta=r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8)
def serpoly(expr):
 terms=[]
 for mon,co in s.Poly(expr,x,r,z,domain=s.QQ_I).terms():
  a,b=s.expand(co).as_real_imag();coeff='('+str(a)+'+('+str(b)+')*ii)';factors=['('+str(v)+'^'+str(int(e))+')'for v,e in zip([x,r,z],mon)if e];terms.append(coeff+('*'+'*'.join(factors)if factors else ''))
 return '+'.join(terms)if terms else'0'
def sparse(expr):
 return[[list(mon),str(s.expand(co).as_real_imag()[0]),str(s.expand(co).as_real_imag()[1])]for mon,co in s.Poly(expr,x,r,z,domain=s.QQ_I).terms()if co]
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
output=[]
for k,c in enumerate(cases):
 polys=[s.sympify(p,locals=local)for p in c['polynomials']]+[z*delta-1];source='ring R=(0,ii),(x,r,z),dp;minpoly=ii^2+1;short=0;option(redSB);\nideal J='+','.join(serpoly(p)for p in polys)+';\n'
 source+='matrix L=lift(J,ideal(1));matrix C=matrix(J)*L;if(ncols(L)!=1 || nrows(L)!=ncols(J) || C[1,1]!=1){ERROR("BAD_LIFT");}\nprint("BEGIN_LIFT");for(int j=1;j<=ncols(J);j++){print("COEF_BEGIN");print(L[j,1]);print("COEF_END");};print("END_LIFT");quit;\n'
 stem='work/2771_unit_lift_'+str(k);Path(stem+'.sing').write_text(source);print('START_LIFT',k,c['label'],flush=True)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',stem+'.sing'],env=env,text=True,capture_output=True,timeout=45)
 except subprocess.TimeoutExpired:print('LIFT_TIMEOUT_NOT_PROOF',k,flush=True);raise
 Path(stem+'_raw.txt').write_text(rr.stdout+rr.stderr);assert rr.returncode==0 and'?'not in rr.stdout and'END_LIFT'in rr.stdout,(rr.stdout[-2000:],rr.stderr)
 coeffs=[]
 for chunk in rr.stdout.split('COEF_BEGIN')[1:]:coeffs.append(s.sympify(chunk.split('COEF_END')[0].replace('\n',' ').replace('^','**').strip(),locals=local))
 assert len(coeffs)==len(polys);out={'label':c['label'],'polynomials':list(map(sparse,polys)),'coefficients':list(map(sparse,coeffs)),'source_polynomials':c['polynomials']};output.append(out);Path(stem+'.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('EXACT_UNIT_LIFT_EXTRACTED',k,'terms',sum(len(q)for q in out['coefficients']),'seconds',time.monotonic()-start,flush=True)
Path('work/2771_surface_unit_lifts.json').write_text(json.dumps(output,separators=(',',':'))+'\n');print('FIVE_ORIGINAL_UNIT_LIFTS_EXTRACTED',time.monotonic()-start,flush=True)
