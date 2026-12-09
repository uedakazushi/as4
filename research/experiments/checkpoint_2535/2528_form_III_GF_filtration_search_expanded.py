"""Original rational formIII family: exact PBW-order search, no ambient-necessity claim."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:q,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);v=s.Matrix([(3*q*q+1)/(2*q*q),(-q*q-2*q+1)/(2*q),-1,1/q,(-3*q*q+2*q-1)/(4*q),2-q,(q*q+1)**2/(4*q),(-q*q+2*q+1)/2,(-3*q*q+2*q-1)/(2*q),(q*q+1)/2,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
K=s.QQ_I.frac_field(q);CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix
a,b,c,dd=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(z)for z in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+q*a*c]],*[s.I*z for z in WEDGES])).convert_to(K);relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));cases=[]

from flint import nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
base=GaussianMultivariateFunctionField(q);prime=1000000009;at=3;im=int(s.sqrt_mod(-1,prime,all_roots=True)[0])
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
zero,_=addnode([],{'empty':True});standard=[[int(i==j)for j in range(4)]for i in range(4)];rho=K.from_sympy((1-s.I)/(q-s.I));ell=K.from_sympy(-(1+s.I)*(q-s.I)/2);symbolic_points=[[K.convert(c)for c in row]for row in standard]+[[K.one,ell,K.zero,rho]];points=[[sample(c)for c in row]for row in symbolic_points]
for size in range(1,6):
 for subset in itertools.combinations(range(5),size):addnode([points[j]for j in subset],{'span_points':subset})
full=lookup[rowbasis(standard,4)];print('GF_FORM_III_INITIAL_SPACES',len(nodes),flush=True)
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
 good=closed_collection();print('GF_FORM_III_FLAG_SEARCH_ROUND',round0,'NODES',len(nodes),'EDGES',sum(map(len,edges.values())),'CLOSED_GOOD',len(good),'FULL_INCLUDED',full in good,'SECONDS',time.monotonic()-start,flush=True)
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
report={'scope':'GF DISCOVERY ONLY of finite apolarKoszulfiltration; noQQgeneric/closedASproof','prime':prime,'i_mod':im,'parameter':at,'nodes':nodes,'edges':edges,'filtration':result,'symbolic_initial_points':[[str(s.factor(c.as_expr()))for c in row]for row in symbolic_points],'seconds':time.monotonic()-start};Path('work/2528_form_III_GF_filtration_search_expanded.json').write_text(json.dumps(report,indent=2)+'\n');print('GF_FORM_III_FILTRATION_SEARCH_FINISHED',result,'SECONDS',time.monotonic()-start,flush=True)
