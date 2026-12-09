"""GF discovery only at A0=0: original constant Pf spans and residual two-variable saturated ideals."""
import sys,json,time,itertools,os
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mpoly_ctx,nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_nonreduced_211_cas import replay
os.environ['AS4_SINGULAR']='/tmp/as4-cas-clean/root/usr/bin/Singular';start=time.monotonic();p=1481;tp=1432;parameter=s.Symbol('t');data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());iv=lambda a:pow(a,-1,p);N=[]
for row in data['kernel_record']['kernel']:
 N.append([sum(int(a.p)*iv(int(a.q))*pow(tp,int(m[0]),p)for m,a in s.Poly(s.sympify(co,locals={'t':parameter}),parameter,domain=s.QQ).terms())%p for co in row])
AA=[0,4,7,11];DD=[3,5,6,10];remaining=sorted(AA+DD);fw=[5,1,0,3,2,4,5,2,1,1,0,3];results=[]
def make_pf(cx,values):
 C=[[cx.constant(0)for j in range(12)]for i in range(12)]
 for row,(i,j)in zip(N,PAIRS):C[i][j]=sum((values[k]*a for k,a in enumerate(row)if a),cx.constant(0));C[j][i]=-C[i][j]
 @lru_cache(None)
 def pf(ix):
  if not ix:return cx.constant(1)
  return sum((C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),cx.constant(0))
 return pf
for ep,rp in [(1,173),(1,1308),(0,238),(0,1243)]:
 T=tp*tp%p;B=(T*T-23*T+40)%p;C=(T-1)*(T*T-20*T+28)%p;mu=-C*iv(8*tp*B)%p if ep else 1;lam=-(T-6)*(mu+tp*iv(4))%p if ep else -(T-6)%p;bv={1:((1 if ep else 0)-rp)*iv(4)%p,2:lam,8:((1 if ep else 0)+3*rp)*iv(8)%p,9:mu};cx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in remaining),p,ordering='lex');vs=cx.gens();values={j:vs[k]for k,j in enumerate(remaining)};values.update({j:cx.constant(c)for j,c in bv.items()});pf=make_pf(cx,values);P=pf(tuple(range(6)));spaces=[];rec={'prime':p,'t':tp,'eta':ep,'r':rp,'B':bv,'blocks':[]}
 for char,block in [(0,AA),(1,DD)]:
  indices=[ix for ix in itertools.combinations(range(12),8)if sum(fw[j]for j in ix)%3==char];sources=[pf(ix)for ix in indices];targets=[P*values[j]for j in block];dd=[q.to_dict()for q in sources];td=[q.to_dict()for q in targets];mons=sorted({m for q in dd+td for m in q});mi={m:j for j,m in enumerate(mons)}
  def row(q):
   out=[0]*len(mons)
   for m,c in q.items():out[mi[m]]=int(c)
   return out
  E,rank=nmod_mat([row(q)for q in dd],p).rref();cols=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(q)for q in td];rem=nmod_mat(TT,p)-nmod_mat([[q[j]for j in cols]+[0]*(len(sources)-rank)for q in TT],p)*E;NN,nul=nmod_mat([[int(rem[k,j])for k in range(4)]for j in range(len(mons))],p).nullspace();necessary=[[int(NN[k,j])for k in range(4)]for j in range(nul)];NL,ldim=nmod_mat(necessary,p).nullspace();line=[[int(NL[k,j])for k in range(4)]for j in range(ldim)];rec['blocks'].append({'block':block,'source_rank':rank,'monomials':len(mons),'necessary_linear_space_dimension':nul,'necessary_linear_forms':necessary,'remaining_linear_dimension':ldim,'remaining_vectors':line});spaces.append(line);print('GF_A0_AD_NECESSITY',ep,rp,block,'rank',rank,'necessary',nul,'remaining',ldim,line,flush=True)
 if all(len(line)==1 for line in spaces):
  c2=nmod_mpoly_ctx.get(('U','V'),p,ordering='lex');U,V=c2.gens();values={j:c2.constant(c)for j,c in bv.items()};values.update({j:U*c for j,c in zip(AA,spaces[0][0])});values.update({j:V*c for j,c in zip(DD,spaces[1][0])});pf2=make_pf(c2,values);P2=pf2(tuple(range(6)));polys=set()
  for ix in itertools.combinations(range(12),8):
   q=pf2(ix)
   if q:
    c=next(iter(q.to_dict().values()));polys.add(str(q*iv(int(c))))
  script=f'ring R={p},(h,U,V),dp;\nshort=0;\nideal I='+','.join(sorted(polys))+',h*('+str(P2)+')-1;\nideal G=std(I);\nG;\nprint("DIM="+string(dim(G)));\nprint("LENGTH="+string(vdim(G)));\nprint("A0_GF_ONLY_REPLAY_PASS");\nquit;\n';name=f'A0_eta{ep}_r{rp}';Path('work/2470_'+name+'.sing').write_text(script)
  try:cas=replay(script,name,subdir='binary_A0_AD_discovery',marker='A0_GF_ONLY_REPLAY_PASS',timeout=30,return_stdout=True);rec['two_variable_original_saturated_ideal']=cas;print('GF_A0_RESIDUAL_GB',ep,rp,cas['stdout'],flush=True)
  except Exception as exc:rec['CAS_error']=str(exc);print('GF_A0_RESIDUAL_CAS_FAILURE',ep,rp,str(exc),flush=True)
 results.append(rec);Path('work/2470_binary_A0_GF_AD_lines.json').write_text(json.dumps({'scope':'GF DISCOVERY ONLY, no characteristiczero candidatecover or AS claim','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
print('GF_A0_DISCOVERY_DONE',time.monotonic()-start,flush=True)
