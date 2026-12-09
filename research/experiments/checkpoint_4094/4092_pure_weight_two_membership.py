from pathlib import Path
import json,struct,os,subprocess,time
from flint import fmpq_poly
ns={};src=Path('work/4091_pure_weight_two_obstruction.py').read_text().split('record={')[0];exec(compile(src,'fresh_pure_weight_two_small_module','exec'),ns);P=ns['P'];Q=[q for q in ns['Q']if q];u=ns['u'];group=ns['ns']['group'];source=[q*u[k]for q in Q for k in [6,7,8]];cols=[group(q)[0]for q in source+[P]];rows=sorted({r for c in cols for r in c});ids={r:i for i,r in enumerate(rows)}
with Path('work/4092_pure_weight2_module.bin').open('wb')as f:
 f.write(struct.pack('<IIII',0x41533548,len(source),1,len(rows)))
 for j in list(range(len(source)))+[0]:f.write(struct.pack('<I',j))
 for r in rows:f.write(struct.pack('<Q',r))
 for c in cols:
  f.write(struct.pack('<I',len(c)))
  for r,cs in c.items():f.write(struct.pack('<II',ids[r],len(cs)));f.write(struct.pack('<'+'q'*len(cs),*cs))
def vec(c):return'['+','.join(str(fmpq_poly(c.get(r,[]))).replace('x','t')for r in rows)+']'
script='ring r=0,(t),(c,dp);\nshort=0;\noption(redSB);\nmodule M='+','.join(vec(c)for c in cols[:-1])+';\nmodule G=std(M);\nmodule T='+vec(cols[-1])+';\nideal A=std(quotient(G,T));\nprint("PURE_W2_ANN="+string(A));\nif(size(reduce(A[1]*T,G))!=0){print("ERROR_ANN");quit;}\nmatrix Witness=lift(M,A[1]*T);\nfor(int j=1;j<=nrows(Witness);j++){print("WITNESS_"+string(j)+"="+string(Witness[j,1]));}\nprint("PURE_W2_EXACT_DONE");\nquit;\n';path=Path('work/4092_pure_weight2_membership.sing');path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=30);print(run.stdout,run.stderr,flush=True);assert run.returncode==0 and'?'not in run.stdout and'error'not in run.stdout.lower()and'PURE_W2_EXACT_DONE'in run.stdout

# Independent literal polynomial replay uses every ambient component, including trailing zeros.
from flint import fmpq_mpoly_ctx,fmpq_mpoly
pc=fmpq_mpoly_ctx.get(('t',));weights=[]
for line in run.stdout.splitlines():
 if line.startswith('WITNESS_'):
  text=line.split('=',1)[1];q=fmpq_mpoly(text,pc);dd=q.to_dict();weights.append(fmpq_poly([dd.get((j,),0)for j in range(int(q.degrees()[0])+1)])if q else fmpq_poly([]))
assert len(weights)==len(source);acc={}
for col,mul in zip(cols[:-1],weights):
 for row,cs in col.items():acc[row]=acc.get(row,fmpq_poly([]))+mul*fmpq_poly(cs)
for row,cs in cols[-1].items():acc[row]=acc.get(row,fmpq_poly([]))-fmpq_poly(cs)
assert all(not q for q in acc.values());Path('work/4092_pure_weight2_literal.json').write_text(json.dumps({'status':'PASS_LITERAL_QQ_T_PURE_WEIGHT2_P_IN_Q15_LINEAR_IDEAL','weights':[[str(c)for c in q.coeffs()]for q in weights],'all_rows_checked':len(acc)},indent=2)+'\n');print('PASS_LITERAL_ALL_AMBIENT_ROWS_PURE_WEIGHT2_P_MEMBERSHIP')
