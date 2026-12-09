import sys,json
from pathlib import Path
sys.path.insert(0,'code')
ns={};exec(Path('work/1948_traceful_chi1_fiber_span.py').read_text().split('members=[]')[0],ns)
from flint import nmod_mat,fmpq_mpoly_ctx
prime=ns['prime'];rows=ns['rows'];piv=ns['piv'];remainders=[]
for pp in ns['targets']:
 rem=ns['dense'](pp)
 for pivot,row in zip(piv,rows):
  co=rem[pivot]
  if co:rem=[(a-co*b)%prime for a,b in zip(rem,row)]
 remainders.append(rem)
R=nmod_mat(remainders,prime);E,rank=R.rref();cols=[next(j for j in range(E.ncols()) if E[i,j]) for i in range(rank)];print('GF_RESIDUAL_PVI_IMAGE_RANK',rank,flush=True)
ctx=fmpq_mpoly_ctx.get(tuple('u'+str(j) for j in range(rank)),ordering='lex');gg=ctx.gens();lin=[sum((int(R[j,col])*gg[k] for k,col in enumerate(cols)),ctx.constant(0)) for j in range(12)];image=ctx.constant(0)
for mon,co in ns['D']['SS'].to_dict().items():
 assert mon[12]==0;cc=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime;term=ctx.constant(cc)
 for j,exponent in enumerate(mon[:12]):term*=lin[j]**exponent
 image+=term
zero=all(int(co.numerator)%prime==0 for co in image.to_dict().values());print('GF_P_RESTRICTED_TO_RESIDUAL_IMAGE_ZERO',zero,flush=True);Path('work/1973_residual_Pvi_image_probe.json').write_text(json.dumps({'scope':'GF1009fiberdiscoveryONLY','image_rank':rank,'P_image_zero':zero},indent=2)+'\n')
