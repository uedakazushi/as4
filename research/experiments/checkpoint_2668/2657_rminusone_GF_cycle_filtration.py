from pathlib import Path
ns={}
exec(Path('work/2626_y_line_actual_extra_family.py').read_text().split('mode=sys.argv')[0],ns)
globals().update(ns)
q=r
from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
base=GaussianMultivariateFunctionField(q);prime=1009;at=-1;im=int(s.sqrt_mod(-1,prime,all_roots=True)[0])
def sample(c):
 c=base.from_fraction_field(K,c)
 def ev(poly):return sum(int(co.numerator)*pow(int(co.denominator),-1,prime)*pow(at,int(m[0]),prime)for m,co in poly.to_dict().items())%prime
 den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,prime)%prime
ww=list(map(sample,W));dims=[1,4,6,4,1];coords={0:[[1]]};words={0:[0]}
def rowbasis(rows,width):
 if not rows:return()
 EE,rank=nmod_mat(rows,prime).rref();return tuple(tuple(int(EE[i,j])for j in range(width))for i in range(rank))
def matrix(rows,width):return nmod_mat(list(rows),prime)if rows else nmod_mat(0,width,prime)
def null_right(rows,width):
 M=matrix(rows,width);NN,nul=M.nullspace();return nmod_mat([[int(NN[i,j])for j in range(nul)]for i in range(width)],prime)if nul else nmod_mat(width,0,prime)
def leftkernel(M):
 NN,nul=M.transpose().nullspace();return rowbasis([[int(NN[i,j])for i in range(M.nrows())]for j in range(nul)],M.nrows())
for degree in range(1,5):
 width=4**(4-degree);M=nmod_mat([ww[i*width:(i+1)*width]for i in range(4**degree)],prime);EE,rank=M.transpose().rref();rows=[next(j for j in range(EE.ncols())if EE[i,j])for i in range(rank)];B=nmod_mat([[int(M[i,j])for j in range(width)]for i in rows],prime);RR,rank2=B.rref();cc=[next(j for j in range(RR.ncols())if RR[i,j])for i in range(rank2)];BB=nmod_mat([[int(M[i,j])for j in cc]for i in rows],prime);C=nmod_mat([[int(M[i,j])for j in cc]for i in range(M.nrows())],prime)*BB.inv();coords[degree]=C.tolist();words[degree]=rows;assert rank==rank2==dims[degree]
assert coords[1]==[[int(i==j)for j in range(4)]for i in range(4)]
def multiply(degree,point):
 data=coords[degree+1]
 return [[sum(point[k]*int(data[4*word+k][j])for k in range(4))%prime for j in range(dims[degree+1])]for word in words[degree]]
ideals={};nodes=[];lookup={};edges={};tested=set()
def generated(S):return[()]+[rowbasis([row for point in S for row in multiply(degree-1,point)],dims[degree])for degree in range(1,5)]
def addnode(S,origin):
 key=rowbasis(S,4)
 if key in lookup:return lookup[key],False
 idx=len(nodes);lookup[key]=idx;nodes.append({'space':[list(row)for row in key],'origin':origin});ideals[idx]=generated(key);edges[idx]=[];return idx,True
zero,_=addnode([],{'empty':True});standard=[[int(i==j)for j in range(4)]for i in range(4)];cycle_index=int(sys.argv[1])if len(sys.argv)>1 else 2;cy=json.loads(Path('work/2655_rminusone_GF_point_cycles.json').read_text())['cycles'][cycle_index];symbolic_points=[[K.zero,K.zero,K.one,K.zero],[K.zero,K.one,-K.one,K.zero]]+[[K.convert(c)for c in row]for row in cy];points=[[sample(c)for c in row]for row in symbolic_points]
for size in range(1,len(points)+1):
 for subset in itertools.combinations(range(len(points)),size):addnode([points[j]for j in subset],{'span_points':subset})
full=lookup[rowbasis(standard,4)];print('GF_Y_EXTRA_INITIAL_SPACES',len(nodes),flush=True)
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
   if len(SJ)!=di-1 or len(rowbasis(SI+SJ,4))!=di or(I,J)in tested:continue
   tested.add((I,J));xi=next(k for k,row in enumerate(SI)if len(rowbasis(SJ+[row],4))==di);xpoint=SI[xi];NJ=null_right(ideals[J][2],dims[2]);eq=matrix(multiply(1,xpoint),dims[2])*NJ;TS=leftkernel(eq)
   if not TS:continue
   target=generated(TS);expected=[dims[j]-len(ideals[I][j+1])+len(ideals[J][j+1])for j in range(4)]+[1]
   if [len(a)for a in target]!=expected:continue
   okay=True
   for degree in [2,3]:
    eq=matrix(multiply(degree,xpoint),dims[degree+1])*null_right(ideals[J][degree+1],dims[degree+1])
    if leftkernel(eq)!=target[degree]:okay=False;break
   if not okay:continue
   T,added=addnode(TS,{'colon':{'I':I,'J':J,'row_index':xi}});edges[I].append([J,xi,T])
   if added:new_targets.append(T)
 for T in new_targets:
  for size in range(1,len(nodes[T]['space'])):
   for subset in itertools.combinations(range(len(nodes[T]['space'])),size):addnode([nodes[T]['space'][j]for j in subset],{'basis_subset':{'node':T,'rows':subset}})
 good=closed_collection();print('GF_Y_EXTRA_FLAG_SEARCH_ROUND',round0,'NODES',len(nodes),'EDGES',sum(map(len,edges.values())),'CLOSED_GOOD',len(good),'FULL_INCLUDED',full in good,'SECONDS',time.monotonic()-start,flush=True)
 if full in good:break
 if len(nodes)==before or len(nodes)>5000:break
result=None
if full in good:
 chosen={};queue=[full]
 while queue:
  I=queue.pop()
  if I==zero or I in chosen:continue
  edge=next(edge for edge in edges[I]if edge[0]in good and edge[2]in good);chosen[I]=edge;queue+=edge[::2]
 result={'full':full,'table':chosen}
report={'scope':'GF DISCOVERY ONLY of finite apolarKoszulfiltration; noQQgeneric/closedASproof','prime':prime,'i_mod':im,'parameter':at,'nodes':nodes,'edges':edges,'filtration':result,'symbolic_initial_points':[[str(s.factor(c.as_expr()))for c in row]for row in symbolic_points],'seconds':time.monotonic()-start};Path('work/2657_rminusone_GF_cycle_filtration_'+str(cycle_index)+'.json').write_text(json.dumps(report,indent=2)+'\n');print('GF_Y_EXTRA_FILTRATION_SEARCH_FINISHED',result,'SECONDS',time.monotonic()-start,flush=True)
