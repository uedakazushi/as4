import json,sympy as s,os,subprocess,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
source=Path('work/1332_lambda3_generic_c0_points/input.sing').read_text();matrix=source.split('matrix M[6][4]=',1)[1].split(';ideal Q=',1)[0];folder=Path('work/1333_lambda3_generic_c0_modular');folder.mkdir(exist_ok=True);prime=469762049;imag=int(s.sqrt_mod(prime-1,prime));env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def run(sign):
 name='plus'if sign==1 else'minus';ii=imag if sign==1 else prime-imag;target=folder/(name+'.txt');target.unlink(missing_ok=True);script='ring rr=('+str(prime)+',q,s),(a,b),dp;option(redSB);option(redTail);matrix M[6][4]='+matrix.replace('ii',str(ii))+';ideal J=minor(M,4);ideal G=slimgb(J);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("MODULAR_PARAM_POINT_DONE");quit;';path=folder/(name+'.sing');path.write_text(script);start=time.monotonic()
 try:
  rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=90);out=rr.stdout+'\nSTDERR\n'+rr.stderr;(folder/(name+'.log')).write_text(out);print('MOD_PARAM',name,'RETURN',rr.returncode,'SECONDS',time.monotonic()-start,'BYTES',target.stat().st_size if target.exists()else 0,out[-500:],flush=True);assert rr.returncode==0 and'MODULAR_PARAM_POINT_DONE'in rr.stdout and not rr.stderr.strip()and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines())
 except subprocess.TimeoutExpired as exc:out=str(exc.stdout)[-1000:]+'\nTIMEOUT';print(name,'TIMEOUT',flush=True)
 (folder/(name+'.log')).write_text(out)
with ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(run,(1,-1)))
Path('work/1333_lambda3_generic_c0_modular_report.json').write_text(json.dumps({'prime':prime,'i':imag,'scope':'GF(p)(q,s) discoveryinbothGaussianembeddings;notQQproof.'},indent=2)+'\n')
