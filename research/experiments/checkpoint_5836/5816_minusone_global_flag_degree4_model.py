from pathlib import Path
import json,sys,time,itertools,math
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,nmod_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
st=time.monotonic();m=import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model('.',-1,-1);B=json.load(open('work/5809_minusone_global_split_flags.json'))['kernel_basis_12by7'];cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7))+('tau',));W=cx.gens()[:7];tau=cx.gen(7);zero=cx.constant(0);images=[sum((sum((cx.constant(fmpq(c))*tau**e for e,c in enumerate(cs)),zero)*w for cs,w in zip(row,W)),zero)for row in B];ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];raw=m['normalized_Q']+[m['normalized_sources'][1170+i]for i in ixs]+[m['normalized_P']]
def primitive(p):
 if not p:return p
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g
rr=[primitive(p.compose(*(images+[tau])))for p in raw];sources=[q*W[i]*W[j]for q in rr[:15]for i in range(7)for j in range(i,7)]+rr[15:30];targets=[rr[-1]*W[j]for j in range(3,7)];mons=sorted({tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)});where={ex:i for i,ex in enumerate(mons)}
def vector(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(where[ex[:7]],{})[ex[7]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in dd.items()}
sv=[vector(p)for p in sources];tv=[vector(p)for p in targets];prime=1009;at=9

def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
AM=nmod_mat([[md(v.get(i,fmpq_poly([]))(at))for i in range(210)]for v in sv],prime);aug=nmod_mat([[md(v.get(i,fmpq_poly([]))(at))for i in range(210)]for v in sv+tv],prime);print('GLOBAL_FLAG_SECOND_SOURCE_GF_RANK',AM.rank(),'aug',aug.rank(),'seconds',time.monotonic()-st,flush=True)
Path('work/5816_minusone_global_flag_model.json').write_text(json.dumps({'status':'EXACT_GLOBAL_POLYNOMIAL_SEVEN_SPACE_SOURCE_NOT_YET_TARGET_MEMBERSHIP','quadrics':list(map(str,rr[:15])),'border_Phi':list(map(str,rr[15:30])),'P':str(rr[-1]),'top12':list(map(str,images)),'seconds':time.monotonic()-st},indent=2)+'\n')
