import sys,os,subprocess,json;sys.path.insert(0,'code')
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import sympy as s
from sympy.polys.modulargcd import _integer_rational_reconstruction
G=Path('work/1047_double110_modular_exact_network/double3_lambda110_off0_basis.txt').read_text().strip();folder=Path('work/1054_double110_modular_radical_CRT');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';names=['v2','v3','v4','v5','v6','v7','v8','v9','v10','v11','v12','v13','v14','h'];vs=s.symbols(' '.join(names));local=dict(zip(names,vs))
def run(p):
 (folder/(str(p)+'_basis.txt')).unlink(missing_ok=True)
 path=folder/(str(p)+'.sing');path.write_text('LIB "primdec.lib";ring r='+str(p)+',('+','.join(names)+'),dp;option(redSB);option(redTail);ideal G=std(ideal('+G+'));ideal H=interred(std(radical(G)));print("DIM");dim(H);print("SIZE");ncols(H);write("'+str((folder/(str(p)+'_basis.txt')).resolve())+'",string(H));print("DONE");quit;\n');r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=55);assert r.returncode==0 and'DONE'in r.stdout and not r.stderr.strip()and not any(x.lstrip().startswith('?')for x in r.stdout.splitlines());print('GF_RADICAL',p,r.stdout,flush=True);return p
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,p)for p in(1009,1013)]):f.result()
def parsed(prime):
 result={}
 for raw in (folder/(str(prime)+'_basis.txt')).read_text().strip().split(','):
  pol=s.Poly(s.sympify(raw.replace('^','**'),locals=local),*vs,modulus=prime);lm=pol.LM(order='grevlex').exponents;terms={mon:int(co)%prime for mon,co in pol.terms()};lc=terms[lm];terms={mon:co*pow(lc,-1,prime)%prime for mon,co in terms.items()};assert lm not in result;result[lm]=terms
 return result
A,B=parsed(1009),parsed(1013);assert A.keys()==B.keys();out=[];M=1009*1013
for lm in sorted(A,reverse=True):
 terms={}
 for mon in A[lm].keys()|B[lm].keys():
  aa,bb=A[lm].get(mon,0),B[lm].get(mon,0);c=aa+1009*((bb-aa)*pow(1009,-1,1013)%1013);rr=_integer_rational_reconstruction(int(c),int(M),s.ZZ);assert rr is not None,(lm,mon,c);terms[mon]=s.QQ.to_sympy(rr)
 out.append(s.Poly.from_dict(terms,vs,domain=s.QQ).as_expr())
(folder/'reconstructed_targets.json').write_text(json.dumps(list(map(str,out)),indent=2)+'\n');print('RECONSTRUCTED_QQ_TARGETS',len(out),flush=True)
def fmt(poly):
 terms=[]
 for mon,co in s.Poly(poly,*vs,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip(vs,mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
p=folder/'powers.sing';p.write_text('ring r=0,('+','.join(names)+'),dp;ideal G=std(ideal('+G+'));ideal H='+','.join(fmt(pp)for pp in out)+';intvec POW;for(int j=1;j<=ncols(H);j++){int nn=0;for(int k=1;k<=8;k++){if(reduce(H[j]^k,G)==0){nn=k;break;}}POW[j]=nn;}print("POWERS");POW;print("POWERS_DONE");quit;\n');r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(p)],env=env,capture_output=True,text=True,timeout=55);print(r.stdout);print('STDERR',r.stderr,'RC',r.returncode)
