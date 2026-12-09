from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly,nmod_mat
from importlib import import_module
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();pc2=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');codec=import_module('2977_native_polynomial_binary');rows=[]
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 header=pickle.load(st);ns=header['source_count'];nt=header['target_count']
 for i in range(ns+nt):p,x,e,loc=pickle.load(st);rows.append(codec.unpack_polynomial(p,ctx))
 assert pickle.load(st)['complete']
with gzip.open('work/3195_portable_generic_prefix_and_projection_witness.json.gz','rt')as st:w=json.load(st)
selected=w['initial_selected_source_indices'];factors=[fmpq_mpoly(p,pc2)for p,n in json.loads(Path('work/3205_combined_generic_parameter_H_factors.json').read_text())['factors']if fmpq_mpoly(p,pc2).total_degree()==12];prime=1000000007;results=[]
def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
for number,F in enumerate(factors):
 found=None
 for Y in [3,5,7,11,2]:
  q=F.compose(pc2.gens()[0],pc2.constant(Y));coeff=[0]*(int(q.degrees()[0])+1)
  for m,c in q.to_dict().items():assert m[1]==0;coeff[int(m[0])]=mod(c)
  co,fac=nmod_poly(coeff,prime).factor()
  for p,n in fac:
   if p.degree()!=1:continue
   X=(-int(p[0])*pow(int(p[1]),-1,prime))%prime
   if not X*Y*(X*X-4*Y)*(Y-X+1)*(9*Y-2*X*X-X+1)%prime:continue
   if mod(factors[1-number].compose(pc2.constant(X),pc2.constant(Y)).leading_coefficient())==0:continue
   found=X,Y;break
  if found:break
 assert found is not None;X,Y=found;assert mod(F.compose(pc2.constant(X),pc2.constant(Y)).leading_coefficient())==0;sp=list(g);sp[-2]=ctx.constant(X);sp[-1]=ctx.constant(Y);vals=[p.compose(*sp)for p in rows[:ns]+rows[ns:ns+5]];mm=sorted(set(m for p in vals for m in p.monoms()));where={m:i for i,m in enumerate(mm)};A=nmod_mat(len(mm),ns,prime);B=nmod_mat(len(mm),5,prime)
 for j,p in enumerate(vals):
  for m,c in p.to_dict().items():
   if j<ns:A[where[m],j]=mod(c)
   else:B[where[m],j-ns]=mod(c)
 R,rank=A.rref();cols=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  cols.append(j);j+=1
 T,r2=A.transpose().rref();assert r2==rank;pr=[];j=0
 for i in range(rank):
  while not T[i,j]:j+=1
  pr.append(j);j+=1
 M=nmod_mat([[A[i,j]for j in cols]for i in pr],prime);NB=nmod_mat([[B[i,j]for j in range(5)]for i in pr],prime);Xsol=M.solve(NB);S=nmod_mat([[A[i,j]for j in cols]for i in range(len(mm))],prime);V=S*Xsol;flags=[all(V[i,j]==B[i,j]for i in range(len(mm)))for j in range(5)];oldA=nmod_mat([[A[i,j]for j in selected]for i in range(len(mm))],prime);oldR,oldrank=oldA.rref();rec={'factor_index':number,'point':[X,Y],'prime':prime,'factor_zero_verified':True,'other_factor_nonzero':True,'old_selected49_rank':oldrank,'full87_residual_rank':rank,'source_only_five_plane_membership':flags,'new_regular_source_columns':cols};results.append(rec);print('DEGREE12_MODULAR_CURVE_DIAGNOSTIC',rec,time.monotonic()-start,flush=True)
Path('work/3227_degree12_curve_modular_rank_diagnostics.json').write_text(json.dumps({'status':'MODULAR_CURVE_POINT_DIAGNOSTIC_NOT_QQ_OR_CLOSED_PROOF','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
