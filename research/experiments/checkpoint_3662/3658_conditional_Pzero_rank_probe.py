from pathlib import Path
import json,itertools,functools,subprocess,os,time
source=Path('work/3642_conditional_reduced_Hilbert.py').read_text();exec(compile(source[:source.index('out=[]')],'fresh_conditional_data','exec'));C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in zip(par['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=sum((nmod_mpoly(c,src).compose(*v,*(ctx.constant(a)for a in point))*v[k]for k,c in enumerate(row)),zero);C[j][i]=-C[i][j]
@functools.cache
def pf6(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if k%2==0 else 1)*C[ix[0]][ix[k]]*pf6(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),zero)
ac=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in free[:-1]),p,ordering='lex');av=ac.gens();one=ac.constant(1);qs=[q.compose(*av,one)for q in qr+pr];PP=P.compose(*sub).compose(*av,one);lines=['ring r='+str(p)+',('+','.join('w'+str(j)for j in free[:-1])+',zz),dp;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in qs if q)+','+str(PP)+',zz;','ideal G=std(I);','print("PZERO_VDIM="+string(vdim(G)));','int bad=0;poly remainder;']
for k,ix in enumerate(itertools.combinations(range(12),6)):
 q=pf6(ix).compose(*sub).compose(*av,one);lines+=['remainder=reduce('+str(q)+',G);','if(remainder!=0){bad++;}']
lines+=['print("PZERO_NONZERO_6PFAFFIANS="+string(bad));','print("RANK_PROBE_DONE");','quit;'];Path('work/3658_Pzero_rank.sing').write_text('\n'.join(lines)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/3658_Pzero_rank.sing'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,text=True,timeout=30);Path('work/3658_Pzero_rank.txt').write_text(r.stdout);print(r.stdout,flush=True);assert r.returncode==0 and'?'not in r.stdout and'RANK_PROBE_DONE'in r.stdout
