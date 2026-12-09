from pathlib import Path
prefix=Path('work/3172_fraction_free_generic_planes.py').read_text().split(';active=set(')[0]
exec(compile(prefix+'\n','native_source_and_target_rows','exec'))
from flint import nmod_mat
# Restore all 87 source rows and all ten targets, using native parameter composition.
allrows=[]
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 header=pickle.load(st);ns=header['source_count'];nt=header['target_count']
 for i in range(ns+nt):p,x,e,loc=pickle.load(st);allrows.append(codec.unpack_polynomial(p,ctx))
 assert pickle.load(st)['complete']
prime=1000000007;sp=list(g);sp[-2]=ctx.constant(3);sp[-1]=ctx.constant(5);vals=[p.compose(*sp)for p in allrows];mm=sorted(set(m for p in vals for m in p.monoms()));where={m:i for i,m in enumerate(mm)};A=nmod_mat(len(mm),ns,prime);B=nmod_mat(len(mm),nt,prime)
for j,p in enumerate(vals):
 for m,c in p.to_dict().items():
  value=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
  if j<ns:A[where[m],j]=value
  else:B[where[m],j-ns]=value
R,rank=A.rref();pc=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 pc.append(j);j+=1
T,r2=A.transpose().rref();assert r2==rank;pr=[];j=0
for i in range(rank):
 while not T[i,j]:j+=1
 pr.append(j);j+=1
M=nmod_mat([[A[i,j]for j in pc]for i in pr],prime);NB=nmod_mat([[B[i,j]for j in range(nt)]for i in pr],prime);X=M.solve(NB);S=nmod_mat([[A[i,j]for j in pc]for i in range(len(mm))],prime);V=S*X;member=[all(V[i,j]==B[i,j]for i in range(len(mm)))for j in range(nt)]
report={'status':'CORRECTED_INDIVIDUAL_GF_TARGET_MEMBERSHIP_NOT_QQ_PROOF','prime':prime,'point':[3,5],'source_rank':rank,'individual_source_only_target_membership':member,'prior_bug':'Nonpivot column in sources+all ten targets proves dependence on sources AND earlier targets; it does not establish individual source-only membership. Model6/model10 were incorrectly inferred after the independent model0/model2/model5 targets.','formal622_conditional_and_native_five_plane_identities_affected':False,'seconds':time.monotonic()-start};Path('work/3202_corrected_GF_membership_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
