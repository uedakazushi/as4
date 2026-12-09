import sympy as s,os,subprocess,time,json,resource
from pathlib import Path
text=Path('work/596_full_pfaffians.sing').read_text();prefix=text.split('ideal J=',1)[0].replace('ring r=1009,','ring r=0,');vars=s.symbols('z4 z5 z8 z10 z11 z14 z0 z1 z2 z9 z12 z13 z15 z16 h g');basis=Path('work/626_rational_candidate.txt').read_text().strip().split(',');degrees=[s.Poly(s.sympify(p.replace('^','**')), *vars).total_degree()for p in basis];parts=Path('work/601_proper_pfaffians.sing').read_text().split('ideal J=',1)[1].split(';',1)[0].split(',');hp=parts[-1];assert hp.startswith('h*')
env=os.environ.copy();env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
reports=[]
for name,which in [('quadratic',[j for j,d in enumerate(degrees)if d<=2]),('short_cubic',[j for j,d in enumerate(degrees)if d<=2 or(d<=3 and len(basis[j])<100)])]:
 path=Path('work/629_'+name+'.sing');path.write_text(prefix+'ideal J='+','.join([basis[j]for j in which]+[hp,'g*z0*z1*z2*z9*z12*z13*z15*z16-1'])+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/629_'+name+'_basis.txt",string(G));\nprint("COMPLETED");quit;\n')
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 tm=time.monotonic()
 with Path('work/629_'+name+'.log').open('w')as f:
  try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],stdout=f,stderr=subprocess.STDOUT,env=env,preexec_fn=limit,timeout=30);rc=r.returncode
  except subprocess.TimeoutExpired:rc=124
 rec={'case':name,'count':len(which),'indices':which,'seconds':round(time.monotonic()-tm,3),'exit_code':rc};reports.append(rec);print(rec,flush=True)
Path('work/629_report.json').write_text(json.dumps(reports,indent=2)+'\n')
