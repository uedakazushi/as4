from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly,nmod_mat
st=time.monotonic();src=Path('work/4737_generic_source_block_rank_profile.py').read_text().split('F=[pf')[0];env={'__file__':str(Path('work/4737_generic_source_block_rank_profile.py').resolve())};exec(compile(src,'fresh_Q','exec'),env);Q=env['Q'];prime=1000000007;point=[2,3,7]
def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
def val(ex,c):return mod(c)*2**ex[12]*3**ex[13]*7**ex[14]%prime
q=[]
for poly in Q:
 d={}
 for ex,c in poly.to_dict().items():d[ex[:12]]=(d.get(ex[:12],0)+val(ex,c))%prime
 q.append({e:c for e,c in d.items() if c})
pairs=list(itertools.combinations_with_replacement(range(12),2));pidx={a:i for i,a in enumerate(pairs)};rec=json.load(open('work/4743_universal_quadric_linear_syzygies.json'));from flint import fmpq_mpoly_ctx
pc=fmpq_mpoly_ctx.get(('x','y','t'));sv=[]
for row in rec['linear_syzygy_coefficient_polynomials']:
 v=[]
 for s in row:
  p=fmpq_mpoly(s,pc);v.append(sum(mod(c)*2**e[0]*3**e[1]*7**e[2] for e,c in p.to_dict().items())%prime)
 sv.append(v)
columns=[];labels=[]
for l in range(15):
 for k in range(12):
  a=[0]*1170
  for i in range(15):
   for j in range(12):a[78*i+pidx[tuple(sorted((j,k)))]]=(a[78*i+pidx[tuple(sorted((j,k)))]]+sv[l][12*i+j])%prime
  columns.append(a);labels.append(['linear_syzygy_multiple',l,k])
for i,j in itertools.combinations(range(15),2):
 a=[0]*1170
 for ex,c in q[j].items():w=tuple(k for k in range(12) for _ in range(ex[k]));a[78*i+pidx[w]]=c
 for ex,c in q[i].items():w=tuple(k for k in range(12) for _ in range(ex[k]));a[78*j+pidx[w]]=-c%prime
 columns.append(a);labels.append(['Koszul_quadric_pair',i,j])
K=nmod_mat(columns,prime).transpose();R,rk=K.rref();assert rk==255;cols=[next(j for j in range(285) if R[i,j]) for i in range(255)];B=nmod_mat([[K[i,j] for i in range(1170)] for j in cols],prime);RR,rk=B.rref();assert rk==255;rows=[next(j for j in range(1170) if RR[i,j]) for i in range(255)];det=int(nmod_mat([[K[i,j] for j in cols] for i in rows],prime).det());assert det;print('PASS_POSITIVE_255_QUADRATIC_SYZYGY_MINOR',time.monotonic()-st,flush=True)
mons=[tuple(w.count(j) for j in range(12)) for w in itertools.combinations_with_replacement(range(12),4)];mi={ex:i for i,ex in enumerate(mons)};M=nmod_mat(1365,1170,prime)
for i,d in enumerate(q):
 for j,w in enumerate(pairs):
  for ex,c in d.items():ee=list(ex);ee[w[0]]+=1;ee[w[1]]+=1;M[mi[tuple(ee)],78*i+j]=c
assert M*K==nmod_mat(1365,285,prime);R,rk=M.rref();assert rk==915;cs=[next(j for j in range(1170) if R[i,j]) for i in range(915)];T=nmod_mat([[M[i,j] for i in range(1365)] for j in cs],prime);R,rk=T.rref();assert rk==915;rs=[next(j for j in range(1365) if R[i,j]) for i in range(915)];dd=int(nmod_mat([[M[i,j] for j in cs] for i in rs],prime).det());assert dd
report={'status':'PASS_GENERIC_Q15_DEGREE4_RANK_915_BY_UNIVERSAL_SYZYGIES_AND_POSITIVE_MINORS','prime':prime,'point':point,'source_order':'Qi*(Vj Vk), lex combinations_with_replacement','kernel_positive_minor':{'rows':rows,'columns':cols,'column_labels':[labels[j] for j in cols],'determinant':det},'source_positive_minor':{'rows':rs,'columns':cs,'determinant':dd},'generic_source_rank':915,'generic_kernel_dimension':255,'QQ_upper_proof':'The 180 linear-syzygy multiples and105 Koszul pairs are QQ[x,y,t,V] identities. Nonzero255minor implies 255 independent identities over QQ(x,y,t), hence source rank <=1170-255=915. Nonzero915source minor gives reverse inequality.','seconds':time.monotonic()-st};Path('work/4748_quadric_degree_four_kernel.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
