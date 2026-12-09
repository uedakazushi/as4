from pathlib import Path
import json,gzip,pickle,sys,time
sys.path.insert(0,'work')
from importlib import import_module
from flint import fmpq_mpoly_ctx,nmod_mat
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();codec=import_module('2977_native_polynomial_binary');polys=[]
with gzip.open('work/3241_off_old49_support_unit_elimination.binary.gz','rb')as st:
 meta=pickle.load(st)
 for i in range(meta['basis_count']+87):p,x,e,loc=pickle.load(st);polys.append(codec.unpack_polynomial(p,ctx))
 assert pickle.load(st)['complete']
polys=polys[meta['basis_count']:];sel=meta['old49_selected'];inside=meta['inside_source_indices'];pts=json.loads(Path('work/3242_remaining_frame_points_GF.json').read_text());prime=pts['prime'];mons=sorted(set(m[:12]for i in sel for m in polys[i].monoms()));where={m:i for i,m in enumerate(mons)};results=[]
def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
for X,Y in pts['points']:
 sp=list(g);sp[-2]=ctx.constant(X);sp[-1]=ctx.constant(Y);vals={i:{m[:12]:mod(c)for m,c in polys[i].compose(*sp).to_dict().items()}for i in inside};A=nmod_mat([[vals[i].get(m,0)for i in sel]for m in mons],prime);R,rank=A.rref();j=0;pv=[]
 for k in range(rank):
  while not R[k,j]:j+=1
  pv.append(j);j+=1
 restores=[]
 for i in inside:
  if i in sel:continue
  M=nmod_mat([[A[k,j]for j in range(49)]+[vals[i].get(mons[k],0)]for k in range(len(mons))],prime)
  if M.rank()==49:restores.append(i)
 total=nmod_mat([[vals[i].get(m,0)for i in inside]for m in mons],prime).rank();r={'point':[X,Y],'old_rank':rank,'inside_rank':total,'old_nonpivot_local_indices':[j for j in range(49)if j not in pv],'restoring_residual_source_indices':restores};results.append(r);print('OFF_SUPPORT_FINITE_POINT_RANK',r,time.monotonic()-start,flush=True)
Path('work/3243_off_support_remaining_point_rank.json').write_text(json.dumps({'status':'GF_RANK_SELECTION_NOT_CLOSED_PROOF','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
