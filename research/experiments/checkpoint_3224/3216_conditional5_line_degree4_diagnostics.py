from pathlib import Path
prefix=Path('work/3187_conditional5_degree4_plane_module.py').read_text().split('targets=[P*g[6],P*g[10]];order=')[0]
exec(compile(prefix,'conditional5_all624_sources','exec'))
from flint import fmpq
order=sorted(range(len(allp)),key=lambda i:(len(allp[i]),int(allp[i].total_degree())));allp=[allp[i]for i in order];targets=[P*g[6],P*g[10]];reports=[];prime=1000000007
for name,X,Y in [('xi2',fmpq(2),fmpq(3)),('xi14over13',fmpq(14,13),fmpq(3)),('xi_equals_eta',fmpq(3),fmpq(3))]:
 sp=list(g);sp[-2]=ctx.constant(X);sp[-1]=ctx.constant(Y);vals=[p.compose(*sp)for p in allp+targets];mm=sorted(set(m[:12]for p in vals for m in p.monoms()));where={m:i for i,m in enumerate(mm)};A=nmod_mat(len(mm),len(allp),prime);B=nmod_mat(len(mm),2,prime)
 for j,p in enumerate(vals):
  for m,c in p.to_dict().items():
   value=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
   if j<len(allp):A[where[m[:12]],j]=value
   else:B[where[m[:12]],j-len(allp)]=value
 R,rank=A.rref();pc=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  pc.append(j);j+=1
 T,r2=A.transpose().rref();assert r2==rank;pr=[];j=0
 for i in range(rank):
  while not T[i,j]:j+=1
  pr.append(j);j+=1
 M=nmod_mat([[A[i,j]for j in pc]for i in pr],prime);NB=nmod_mat([[B[i,j]for j in range(2)]for i in pr],prime);sol=M.solve(NB);S=nmod_mat([[A[i,j]for j in pc]for i in range(len(mm))],prime);V=S*sol;flags=[all(V[i,j]==B[i,j]for i in range(len(mm)))for j in range(2)];rec={'line':name,'point':[str(X),str(Y)],'source_rank':rank,'individual_target_membership':flags,'selected_source_columns':pc};reports.append(rec);print('LINE_FULL624_GF_DEGREE4',rec['line'],rank,flags,time.monotonic()-start,flush=True)
Path('work/3216_conditional5_line_degree4_diagnostics.json').write_text(json.dumps({'status':'INDIVIDUAL_GF_LINE_MODULE_DIAGNOSTICS_NOT_QQ_OR_CLOSED_PROOF','results':reports,'seconds':time.monotonic()-start},indent=2)+'\n')
