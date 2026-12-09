import sys,gzip,json,time,os,subprocess,resource
from pathlib import Path
from itertools import combinations
sys.path.insert(0,str(Path.cwd()/'code'))
from scalar_quarter_twelve_pfaffian_model import build_model
R,variables,inputs,units,grades=build_model();root=Path('research_inputs/scalar_quarter_twelve_rowspaces');manifest=json.loads((root/'manifest.json').read_text());output={}
for name in manifest['stages'][0]['blocks']:
 data=json.loads(gzip.decompress((root/name).read_bytes()));mons=[tuple(mon)for mon in data['monomials']]
 for entries in data['rref_rows']:
  row={j:R.domain.from_sympy(__import__('sympy').Rational(co))for j,co in entries};divisor=tuple(min(mons[k][j]for k in row)if j in units else 0 for j in range(15));degree=max(sum(mons[k])for k in row)-sum(divisor)
  if degree<=4:
   poly=R.from_dict({tuple(a-b for a,b in zip(mons[k],divisor)):co for k,co in row.items()});output[tuple(poly.terms())]=poly
basis=list(output.values());assert len(basis)==790;Path('work/652_certified_basis.json.gz').write_bytes(gzip.compress(json.dumps([[(mon,str(co))for mon,co in pp.terms()]for pp in basis]).encode()))
def fmt(poly):
 return'+'.join(str(co)+''.join('*'+str(v)+('^'+str(n)if n>1 else'')for v,n in zip(variables,mon)if n)for mon,co in poly.terms()).replace('+-','-')or'0'
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());original=[4,5,8,10,11,14,0,1,2,9,12,13,15,16];remaining=[j for j in original if D['weights'][j]!=[1,1,1,1]];edges={j:(D['weights'][j].index(2),D['weights'][j].index(0))for j in remaining};missing=[{a,b}for a,b in combinations(remaining,2)if set(edges[a]).isdisjoint(edges[b])];hit=next(c for c in combinations(remaining,4)if all(set(c)&p for p in missing));print('BASIS',len(basis),'TERMS',sum(len(p)for p in basis),'HITTING',hit,flush=True)
base=sorted(basis,key=lambda p:(max(map(sum,p)),len(p)));eqs=list(map(fmt,base))+[fmt(inputs[-1])];prefix='ring r=0,('+','.join(map(str,variables))+',g),dp;\n';env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
from concurrent.futures import ThreadPoolExecutor
def run(item):
 name,which=item;path=Path('work/652_'+name+'.sing');path.write_text(prefix+'ideal J='+','.join(eqs+['g*'+'*'.join('z'+str(j)for j in which)+'-1'])+';\nideal G=slimgb(J);\nprint("SIZE");size(G);\nif(size(G)==1 && G[1]==1){print("CERTIFIED_NECESSARY_UNIT_PASS");}\nprint("COMPLETED");quit;\n')
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 tm=time.monotonic()
 with Path('work/652_'+name+'.log').open('w')as f:
  try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=55);rc=r.returncode
  except subprocess.TimeoutExpired:rc=124
 out=Path('work/652_'+name+'.log').read_text();rec={'case':name,'inverse_factors':which,'seconds':time.monotonic()-tm,'exit':rc,'unit':'CERTIFIED_NECESSARY_UNIT_PASS'in out,'completed':'COMPLETED'in out};print(rec,flush=True);return rec
with ThreadPoolExecutor(max_workers=2)as ex:reports=list(ex.map(run,[('four',hit),('eight',remaining)]))
Path('work/652_report.json').write_text(json.dumps(reports,indent=2)+'\n')
