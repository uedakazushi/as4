from pathlib import Path
import json,gzip,itertools,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3499_eight_variable_reduced_model.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in D['remaining_variables']]+['x','y','t']),ordering='lex');quads=[fmpq_mpoly(q,ctx)for q in D['quadrics']];mons=[(0,)*8]+[tuple(int(j==i)for j in range(8))for i in range(8)]+[tuple(int(k==i)+int(k==j)for k in range(8))for i in range(8)for j in range(i,8)];where={m:i for i,m in enumerate(mons)};p=1009
bycomplexity=sorted(range(len(quads)),key=lambda j:(len(quads[j]),max(sum(m[8:])for m in quads[j].monoms())))
def matrix(at,ids):
 M=nmod_mat(len(ids),len(mons),p)
 for i,j in enumerate(ids):
  for m,c in quads[j].to_dict().items():M[i,where[m[:8]]]+=int(c.numerator)*pow(int(c.denominator),-1,p)*pow(at[0],m[8],p)*pow(at[1],m[9],p)*pow(at[2],m[10],p)
 return M
M=matrix((2,3,7),bycomplexity);R,rank=M.transpose().rref();piv=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 piv.append(bycomplexity[j]);j+=1
base_rank=matrix((0,0,0),piv).rank();print('SPARSE_SELECTED',rank,'base_rank',base_rank,'terms',[len(quads[i])for i in piv],'TOTAL',sum(len(quads[i])for i in piv),flush=True)
D['sparse_generic_independent_indices']=piv;D['sparse_base_rank']=base_rank;Path('work/3500_sparse_eight_variable_model.json.gz').write_bytes(gzip.compress(json.dumps(D).encode()))
for char in ['0','1009']:
 for method in ['std','slimgb']:
  lines=['ring r=('+char+',x,y,t),('+','.join('v'+str(j)for j in D['remaining_variables'])+'),dp;','option(redSB);','ideal I='+','.join(str(quads[i])for i in piv)+';','int t0=timer;','ideal G='+method+'(I);','print("SPARSE8_GB_SIZE="+string(size(G)));','print("SPARSE8_GB_VDIM="+string(vdim(G)));','print("SPARSE8_GB_TIME="+string(timer-t0));','write("work/3500_GB_'+char+'_'+method+'.txt",G);','print("SPARSE8_GB_COMPLETE");','quit;'];Path('work/3500_sparse_eight_'+char+'_'+method+'.sing').write_text('\n'.join(lines)+'\n')
