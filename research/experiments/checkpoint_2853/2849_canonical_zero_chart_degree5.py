from pathlib import Path
import json,sympy as s,time,sys
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);data=json.loads(Path('work/2840_canonical_full_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row[:11]]for row in data['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();P=nn['SS'];L=[g[0]+g[-2]*g[8]-g[-2]*g[10],g[1]-g[8]-2*g[9]+2*g[10],g[2]-g[8]-g[9]+g[10],g[3]+g[8]+g[9]-g[10],2*g[4]-g[8],g[5]-(g[-2]-1)*(g[8]+g[9])-g[10],g[6]-g[8]-g[9]-(g[-2]-1)*g[10],g[7]-g[8]-2*g[9]];sources=[(ix,k,p*g[k])for ix,p in nn['sources']for k in range(11)];targets=[P*g[10]*l for l in L];mons=sorted(set(m[:11]for _,_,p in sources for m in p.to_dict())|set(m[:11]for p in targets for m in p.to_dict()));col={m:j for j,m in enumerate(mons)};prime=1009;xx,ee=2,3
print('CANONICAL_FULL_DEGREE5_MODULE_READY',len(sources),len(mons),sum(len(p)for _,_,p in sources),time.monotonic()-start,flush=True)
def row(p):
 out=[0]*len(mons)
 for m,c in p.to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,m[-2],prime)*pow(ee,m[-1],prime)%prime;k=col[m[:11]];out[k]=(out[k]+co)%prime
 return out
rows=[row(p)for _,_,p in sources];rank=nmod_mat(rows,prime).rank();extra=nmod_mat(rows+[row(p)for p in targets],prime).rank();print('CANONICAL_NUMERIC_GF_FULL_P_U10_L_MODULE_RANK',rank,extra,rank==extra,time.monotonic()-start,flush=True)
Path('work/2849_canonical_zero_chart_degree5.json').write_text(json.dumps({'status':'FIXED_GENERIC_NUMERIC_GF_DEGREE5_SCREEN_ONLY','xi':xx,'eta':ee,'prime':prime,'sources':len(sources),'columns':len(mons),'source_rank':rank,'augmented_target_rank':extra,'all8targets_in_span':rank==extra,'seconds':time.monotonic()-start},indent=2)+'\n')
