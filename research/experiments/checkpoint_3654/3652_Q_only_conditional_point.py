from pathlib import Path
import json,os,subprocess,itertools,time
from flint import nmod_mat
source=Path('work/3642_conditional_reduced_Hilbert.py').read_text();exec(compile(source[:source.index('out=[]')],'fresh_conditional_Q','exec'));mons=[]
for ii in itertools.combinations_with_replacement(range(9),4):
 m=[0]*9
 for j in ii:m[j]+=1
 mons.append(tuple(m))
where={m:i for i,m in enumerate(mons)};A=nmod_mat(495,675,p)
for k,q in enumerate(qr):
 for j,(a,b)in enumerate(itertools.combinations_with_replacement(range(9),2)):
  for m,c in (q*rv[a]*rv[b]).to_dict().items():A[where[m],45*k+j]=int(c)
print('Q_ONLY_H4',495-A.rank(),flush=True)
s=Path('work/3643_conditional_saturation.sing').read_text();head=s[:s.index('ideal I=')];ac=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in free[:-1]),p,ordering='lex');av=ac.gens();qq=[q.compose(*av,ac.constant(1))for q in qr];PP=P.compose(*sub).compose(*av,ac.constant(1));text=head+'ideal I='+','.join(str(q)for q in qq if q)+',zz*('+str(PP)+')-1;\nideal G=std(I);\nprint("Q_ONLY_PUNIT_VDIM="+string(vdim(G)));\nprint("Q_ONLY_DONE");\nquit;\n';Path('work/3652_Q_only.sing').write_text(text);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/3652_Q_only.sing'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,text=True,timeout=30);Path('work/3652_Q_only.txt').write_text(r.stdout);print(r.stdout,flush=True);assert r.returncode==0 and'?'not in r.stdout and'Q_ONLY_DONE'in r.stdout
