"""GF discovery of the two off-plane B points, original tensors and PBW."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
p=1009;tp=439;im=int(s.sqrt_mod(-1,p,all_roots=True)[0]);parameter=s.Symbol('t');data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());start=time.monotonic()
def param(expr):
 out=0
 for m,c in s.Poly(expr,parameter,domain=s.QQ_I).terms():
  a,b=s.expand(c).as_real_imag();out+=(int(a.p)*pow(int(a.q),-1,p)+im*int(b.p)*pow(int(b.q),-1,p))*pow(tp,int(m[0]),p)
 return out%p
N=[[param(s.sympify(c,locals={'t':parameter}))for c in row]for row in data['kernel_record']['kernel']];a,b,c,d=Y;frame=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+parameter*b*c]],*[s.I*q for q in WEDGES]);Fm=nmod_mat([[param(c)for c in row]for row in frame.tolist()],p)
nilroots=s.sqrt_mod(-2,p,all_roots=True);assert len(nilroots)==2;zp=(-tp+int(nilroots[0]))*pow(2,-1,p)%p;zm=(-tp-int(nilroots[0]))*pow(2,-1,p)%p
G=nmod_mat([[1,0,0,0],[0,1,zp,0],[0,1,zm,0],[0,0,0,1]],p);GG=nmod_mat([[int(G[i//4,j//4])*int(G[i%4,j%4])%p for j in range(16)]for i in range(16)],p)
results=[]
for rm in [im,-im%p]:
 v=[0]*12;v[1]=(1-rm)*pow(4,-1,p)%p;v[2]=3*tp*pow(4,-1,p)%p;v[8]=(1+3*rm)*pow(8,-1,p)%p;v[9]=-tp*pow(8,-1,p)%p;C=[[0]*12 for i in range(12)]
 for row,(i,j)in zip(N,PAIRS):C[i][j]=sum(c*q for c,q in zip(row,v))%p;C[j][i]=-C[i][j]%p
 CC=nmod_mat(C,p);W=Fm*CC*Fm.transpose();ww=list(map(int,sum(W.tolist(),[])));outer=nmod_mat([ww[i*64:(i+1)*64]for i in range(4)],p).rank();E,rank=W.rref();cols=[next(j for j in range(16)if E[k,j])for k in range(rank)];R=nmod_mat([[int(W[i,j])for j in cols]for i in range(16)],p);Rn=GG*R;pbw=[]
 for order in itertools.permutations(range(4)):
  words=[(i,j)for i in order for j in order];RR,rrank=nmod_mat([[int(Rn[4*i+j,k])for i,j in words]for k in range(Rn.ncols())],p).rref();piv=[next(j for j in range(RR.ncols())if RR[k,j])for k in range(rrank)];lead={words[j]for j in piv};wanted={(order[i],order[j])for i in range(4)for j in range(i+1,4)}
  if lead!=wanted:continue
  rules={words[col]:{words[j]:-int(RR[k,j])%p for j in range(col+1,16)if RR[k,j]}for k,col in enumerate(piv)}
  from functools import lru_cache
  @lru_cache(None)
  def nf(word):
   for pos in range(len(word)-1):
    if word[pos:pos+2]in rules:
     out={}
     for pair,c in rules[word[pos:pos+2]].items():
      for w,d in nf(word[:pos]+pair+word[pos+2:]).items():out[w]=(out.get(w,0)+c*d)%p
     return{w:c for w,c in out.items()if c}
   return{word:1}
  def reduce_at(word,pos):
   out={}
   for pair,c in rules[word[pos:pos+2]].items():
    for w,d in nf(word[:pos]+pair+word[pos+2:]).items():out[w]=(out.get(w,0)+c*d)%p
   return{w:c for w,c in out.items()if c}
  overlaps=[tuple(order[j]for j in cc)for cc in itertools.combinations(range(4),3)];ok=all(reduce_at(w,0)==reduce_at(w,1)for w in overlaps);pbw.append({'order':order,'all_four_overlaps_zero':ok})
 growth=[1,4,10]
 rel=[[int(R[i,j])for i in range(16)]for j in range(6)]
 for degree in [3,4,5]:
  rows=[]
  for pos in range(degree-1):
   for left in range(4**pos):
    for right in range(4**(degree-pos-2)):
     for q in rel:
      row=[0]*(4**degree)
      for word,co in enumerate(q):row[(left*16+word)*4**(degree-pos-2)+right]=co
      rows.append(row)
  growth.append(4**degree-nmod_mat(rows,p).rank())
 rec={'r':rm,'B_v':v,'rank_original_C':CC.rank(),'rank_SS':nmod_mat([row[:6]for row in C[:6]],p).rank(),'outer_rank':outer,'middle_rank':rank,'isotropic_change_nil_roots':[zp,zm],'PBW_orders':pbw,'primal_H_through5_mod_p':growth,'original_W_mod_p':ww,'original_relation_columns':cols};results.append(rec);print('GF_ONLY_EXTRA_B_TENSOR', {k:v for k,v in rec.items()if k not in ['original_W_mod_p']},'SECONDS',time.monotonic()-start,flush=True)
Path('work/2422_binary_T2_extra_B_candidates_PBW_probe.json').write_text(json.dumps({'scope':'GF DISCOVERY ONLY; exact char0 rank/regularity/candidatecover still needed','prime':p,'t':tp,'results':results,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n')
