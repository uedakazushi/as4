from pathlib import Path
import runpy,json,itertools,time
ns=runpy.run_path('work/4629_candidate_finite_filtration.py',run_name='setup');globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
from flint import nmod_mat
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));rec=next(r for r in json.load(open('work/4625_reduced_candidate_coordinates.json')) if r['n']=='7');out=[]
for fi in [0,1]:
 K,W,data=simplify(rec,rec['Gaussian_factors'][fi]);F=Wrapped(K);C,frame,R=original_setup(rec,K,W,source,family);Q=NativeQuadraticFunctionField(F,1);p,sq,emb=embedding(F,Q)
 def sample(a):return sq(Q(F(a)))
 FC=[[sum((K.mul(frame[i][j],C[j][k]) for j in range(12)),Z) for k in range(12)] for i in range(16)];ww=[sample(sum((K.mul(FC[i][k],frame[j][k]) for k in range(12)),Z)) for i in range(16) for j in range(16)]
 dims=[1,4,6,4,1];coords={0:[[1]]};words={0:[0]}
 def rowbasis(rows,width):
  if not rows:return ()
  E,rank=nmod_mat(rows,p).rref();return tuple(tuple(int(E[i,j]) for j in range(width)) for i in range(rank))
 def matrix(rows,width):return nmod_mat(list(rows),p) if rows else nmod_mat(0,width,p)
 def null_right(rows,width):
  M=matrix(rows,width);N,nul=M.nullspace();return nmod_mat([[int(N[i,j]) for j in range(nul)] for i in range(width)],p) if nul else nmod_mat(width,0,p)
 def leftkernel(M):
  N,nul=M.transpose().nullspace();return rowbasis([[int(N[i,j]) for i in range(M.nrows())] for j in range(nul)],M.nrows())
 for degree in range(1,5):
  width=4**(4-degree);M=nmod_mat([ww[i*width:(i+1)*width] for i in range(4**degree)],p);E,rank=M.transpose().rref();rows=[next(j for j in range(E.ncols()) if E[i,j]) for i in range(rank)];B=nmod_mat([[int(M[i,j]) for j in range(width)] for i in rows],p);T,rk=B.rref();cols=[next(j for j in range(T.ncols()) if T[i,j]) for i in range(rk)];square=nmod_mat([[int(M[i,j]) for j in cols] for i in rows],p);coords[degree]=(nmod_mat([[int(M[i,j]) for j in cols] for i in range(M.nrows())],p)*square.inv()).tolist();words[degree]=rows;assert rank==rk==dims[degree]
 def multiply(degree,point):return [[sum(point[k]*int(coords[degree+1][4*word+k][j]) for k in range(4))%p for j in range(dims[degree+1])] for word in words[degree]]
 ideals={};nodes=[];lookup={};edges={};tested=set()
 def generated(S):return [()]+[rowbasis([row for point in S for row in multiply(degree-1,point)],dims[degree]) for degree in range(1,5)]
 def addnode(S,origin):
  key=rowbasis(S,4)
  if key in lookup:return lookup[key],False
  idx=len(nodes);lookup[key]=idx;nodes.append({'space':[list(row) for row in key],'origin':origin});ideals[idx]=generated(key);edges[idx]=[];return idx,True
 zero,_=addnode([],{'empty':True});standard=[[int(i==j) for j in range(4)] for i in range(4)];initial=standard+[[0,1,emb[1],0],[0,1,-emb[1],0]]
 for size in range(1,len(initial)+1):
  for subset in itertools.combinations(range(len(initial)),size):addnode([initial[j] for j in subset],{'span_points':subset})
 full=lookup[rowbasis(standard,4)]
 def closed_collection():
  good=set(range(len(nodes)))
  while True:
   bad={i for i in good if i!=zero and not any(j in good and t in good for j,x,t in edges[i])}
   if not bad:return good
   good-=bad
 for round0 in range(8):
  before=len(nodes);current=list(range(before));new_targets=[]
  for I in current:
   SI=nodes[I]['space'];di=len(SI)
   if not di:continue
   for J in current:
    SJ=nodes[J]['space']
    if len(SJ)!=di-1 or len(rowbasis(SI+SJ,4))!=di or (I,J) in tested:continue
    tested.add((I,J));xi=next(k for k,row in enumerate(SI) if len(rowbasis(SJ+[row],4))==di);xpoint=SI[xi];eq=matrix(multiply(1,xpoint),dims[2])*null_right(ideals[J][2],dims[2]);TS=leftkernel(eq)
    if not TS:continue
    target=generated(TS);expected=[dims[j]-len(ideals[I][j+1])+len(ideals[J][j+1]) for j in range(4)]+[1]
    if [len(a) for a in target]!=expected:continue
    okay=True
    for degree in [2,3]:
     eq=matrix(multiply(degree,xpoint),dims[degree+1])*null_right(ideals[J][degree+1],dims[degree+1])
     if leftkernel(eq)!=target[degree]:okay=False;break
    if not okay:continue
    T,added=addnode(TS,{'colon':{'I':I,'J':J,'row_index':xi}});edges[I].append([J,xi,T])
    if added:new_targets.append(T)
  for T in new_targets:
   for size in range(1,len(nodes[T]['space'])):
    for subset in itertools.combinations(range(len(nodes[T]['space'])),size):addnode([nodes[T]['space'][j] for j in subset],{'basis_subset':{'node':T,'rows':subset}})
  good=closed_collection();print('SEVEN_DOUBLE_GF_SEARCH',fi,round0,len(nodes),sum(map(len,edges.values())),len(good),full in good,time.monotonic()-st,flush=True)
  if full in good or len(nodes)==before or len(nodes)>1000:break
 chosen={}
 if full in good:
  queue=[full]
  while queue:
   I=queue.pop()
   if I==zero or I in chosen:continue
   edge=next(edge for edge in edges[I] if edge[0] in good and edge[2] in good);chosen[I]=edge;queue+=edge[::2]
 r={'n':'7','factor':fi,'status':'GF_DISCOVERY_ONLY_NO_CHAR0_AS_CONCLUSION','embedding':emb,'nodes':nodes,'edges':edges,'full':full,'chosen_filtration':chosen};out.append(r);Path('work/4630_seven_double_GF_filtration_search.json').write_text(json.dumps(out,indent=2)+'\n')
