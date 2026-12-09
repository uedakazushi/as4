from pathlib import Path
import json,runpy,itertools,time,random
ns=runpy.run_path('work/4629_candidate_finite_filtration.py',run_name='setup');globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
from flint import nmod_mat
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));rec=next(r for r in json.load(open('work/4625_reduced_candidate_coordinates.json')) if r['n']=='7');reports=[]
for fi in [0,1]:
 K,W,data=simplify(rec,rec['Gaussian_factors'][fi]);F=Wrapped(K);C,frame,R=original_setup(rec,K,W,source,family);Q=NativeQuadraticFunctionField(F,1);p,sq,emb=embedding(F,Q)
 def sample(a):return sq(Q(F(a)))
 FC=[[sum((K.mul(frame[i][j],C[j][k]) for j in range(12)),Z) for k in range(12)] for i in range(16)];w=nmod_mat([[sample(sum((K.mul(FC[i][k],frame[j][k]) for k in range(12)),Z)) for j in range(16)] for i in range(16)],p);up=[0,1,emb[1],0];um=[0,1,-emb[1],0];found=None;tested=0;shape=0
 for r,s in itertools.product(range(-4,5),repeat=2):
  if r==s:continue
  raw=[up,um,[1,0,0,r],[1,0,0,s]]
  for perm in itertools.permutations(range(4)):
   if perm[0] not in [0,1]:continue
   P=[raw[j] for j in perm];transform=nmod_mat([[P[i][a]*P[j][b]%p for a in range(4) for b in range(4)] for i in range(4) for j in range(4)],p);M=transform*w;N,nul=M.transpose().nullspace();assert nul==10
   rel=nmod_mat([[int(N[15-j,k]) for j in range(16)] for k in range(nul)],p);E,rank=rel.rref();pivs=[next(j for j in range(16) if E[i,j]) for i in range(rank)];leading={15-j for j in pivs};tested+=1
   if not all(5*j in leading for j in range(4)):continue
   allowed=[word for word in itertools.product(range(4),repeat=5) if all(4*word[j]+word[j+1] not in leading for j in range(4))]
   if allowed:continue
   shape+=1;rules={}
   for row,col in enumerate(pivs):rules[divmod(15-col,4)]={divmod(15-j,4):(-int(E[row,j]))%p for j in range(col+1,16) if E[row,j]}
   @functools.cache
   def reduce_word(word):
    k=next((k for k in range(len(word)-1) if word[k:k+2] in rules),None)
    if k is None:return {word:1}
    out={}
    for pair,c in rules[word[k:k+2]].items():
     for mon,v in reduce_word(word[:k]+pair+word[k+2:]).items():out[mon]=(out.get(mon,0)+c*v)%p
    return {m:c for m,c in out.items() if c}
   okay=True
   for a,b,c in itertools.product(range(4),repeat=3):
    if (a,b) not in rules or (b,c) not in rules:continue
    out={}
    for pair,co in rules[a,b].items():
     for mon,v in reduce_word(pair+(c,)).items():out[mon]=(out.get(mon,0)+co*v)%p
    for pair,co in rules[b,c].items():
     for mon,v in reduce_word((a,)+pair).items():out[mon]=(out.get(mon,0)-co*v)%p
    if any(out.values()):okay=False;break
   if okay:found={'a_d_coefficients':[r,s],'permutation':perm,'leading_words':[list(divmod(j,4)) for j in sorted(leading)]};break
  if found:break
 print('SEVEN_DOUBLE_GF_QUADRATIC_PBW',fi,tested,shape,found,time.monotonic()-st,flush=True);reports.append({'factor':fi,'embedding':emb,'tested':tested,'finite_normal_shapes':shape,'proposal':found,'scope':'GF discovery only; no characteristiczero conclusion'});Path('work/4634_seven_double_quadratic_PBW_search.json').write_text(json.dumps(reports,indent=2)+'\n')
