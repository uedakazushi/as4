from pathlib import Path
prefix=Path('work/3130_second_colon49_generic_fiber_rank.py').read_text().split('selection=')[0]
exec(compile(prefix,'native49_global_necessary_cubics','exec'))
prime=1000000007;sp=list(g);sp[-2]=ctx.constant(690030060);sp[-1]=ctx.constant(22533728);forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]];source=[p.compose(*sp)for p in C49];target=[(f*g[11]**2).compose(*sp)for f in forms];mm=sorted(set(m for p in source+target for m in p.monoms()));where={m:i for i,m in enumerate(mm)};A=nmod_mat(len(mm),49,prime);B=nmod_mat(len(mm),5,prime)
for j,p in enumerate(source+target):
 for m,c in p.to_dict().items():
  z=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
  if j<49:A[where[m],j]=z
  else:B[where[m],j-49]=z
R,rank=A.rref();pc=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 pc.append(j);j+=1
T,r2=A.transpose().rref();assert r2==rank;pr=[];j=0
for i in range(rank):
 while not T[i,j]:j+=1
 pr.append(j);j+=1
M=nmod_mat([[A[i,j]for j in pc]for i in pr],prime);NB=nmod_mat([[B[i,j]for j in range(5)]for i in pr],prime);X=M.solve(NB);S=nmod_mat([[A[i,j]for j in pc]for i in range(len(mm))],prime);V=S*X;flags=[all(V[i,j]==B[i,j]for i in range(len(mm)))for j in range(5)];rec={'status':'INDIVIDUAL_GF_CUBIC_ANSATZ_DIAGNOSTIC_NOT_GLOBAL_QQ_PROOF','point':[690030060,22533728],'prime':prime,'C49rank':rank,'five_Phi_times_S_squared_membership':flags,'seconds':time.monotonic()-start};Path('work/3256_exception_point_cubic_planes_GF.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
