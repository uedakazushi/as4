from pathlib import Path
import json,gzip,time,sys,functools,itertools
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_mat
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();remaining=[1,3,4,6,7,8,9,10];ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in remaining]+['x','y','t']),ordering='lex');pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');zero=ctx.constant(0);one=ctx.constant(1);v={j:g for j,g in zip(remaining,ctx.gens()[:8])};v[11]=one;A=json.load(open('work/3494_exact_QQ_linear_relations.json'));B=json.load(open('work/3497_exact_QQ_linear_relations_d4.json'));L=[[fmpq_mpoly(c,ctx)for c in row]for row in [A['rows'][0],A['rows'][1],B['rows'][3]]];a,b=L[0][0],L[0][5];c,d=L[1][0],L[1][5];D=a*d-b*c;assert D.to_dict().get((0,)*11)==-3;assert L[2][2]==ctx.constant(fmpq(2,3));R=[sum((row[j]*v[j]for j in remaining+[11]),zero)for row in L[:2]];U=[zero for _ in range(12)]
for j in remaining+[11]:U[j]=D*v[j]
U[0]=b*R[1]-d*R[0];U[5]=c*R[0]-a*R[1];U[2]=-sum((L[2][j]*U[j]for j in range(12)if j!=2),zero)*fmpq(3,2)
assert all(not sum((l*u for l,u in zip(row,U)),zero)for row in L);print('THREE_LINEAR_ELIMINATION_PASS','D',D,'Uterms',[len(u)for u in U],time.monotonic()-st,flush=True)
Q=json.loads(gzip.decompress(Path('work/3491_global_QQ_low_quadrics_d2.json.gz').read_bytes()));pm=[ctx.from_dict({(0,)*8+tuple(m):1})for m in Q['parameter_monomials']];quads=[];seen=set();contents=[]
def primitive(q):
 co={}
 for m,c in q.to_dict().items():co.setdefault(m[:8],{})[m[8:]]=c
 g=None
 for d in co.values():
  pp=pc.from_dict(d);g=pp if g is None else g.gcd(pp)
  if g.total_degree()==0:break
 gp=ctx.from_dict({(0,)*8+tuple(m):c for m,c in g.to_dict().items()});qq,rem=divmod(q,gp);assert not rem
 return qq/qq.leading_coefficient(),g
for i,row in enumerate(Q['rows']):
 q=zero
 for k,(aa,bb)in enumerate(Q['coordinate_monomials']):q+=sum((fmpq(row[k*len(pm)+r])*pm[r]for r in range(len(pm))),zero)*U[aa]*U[bb]
 if not q:contents.append('ZERO');continue
 q,g=primitive(q);contents.append(str(g));key=str(q)
 if key not in seen:seen.add(key);quads.append(q)
 if i%20==0:print('PRIMITIVE_QUADRICS',i+1,'unique',len(quads),'maxterms',max(map(len,quads)),time.monotonic()-st,flush=True)
report={'status':'EXACT_QQ_MANUAL_LINEAR_SUBSTITUTION_AND_PARAMETER_CONTENTS_NOT_GENERIC_PF_PROOF','remaining_variables':remaining,'denominator':str(D),'scaled_original_coordinates':list(map(str,U)),'linear_relations':[list(map(str,row))for row in L],'quadrics':list(map(str,quads)),'source_quad_contents':contents,'seconds':time.monotonic()-st};Path('work/3499_eight_variable_reduced_model.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()));print('EIGHT_VARIABLE_QUADS_DONE',len(quads),'maxterms',max(map(len,quads)),time.monotonic()-st,flush=True)
# Generic rank of selected quad equations; choose a sparse basis to reduce input.
mons=list(itertools.product(range(3),repeat=8));mons=[m for m in mons if sum(m)<=2];where={m:i for i,m in enumerate(mons)};M=fmpq_mat(len(quads),len(mons));base=[0]*3
for i,q in enumerate(quads):
 for m,c in q.to_dict().items():
  if not any(m[8:]):M[i,where[m[:8]]]+=c
RR,rank=M.transpose().rref();piv=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 piv.append(j);j+=1
print('SPECIAL_ZERO_QUAD_RANK',rank,'SELECTED',len(piv),time.monotonic()-st,flush=True);report['special_zero_independent_quad_indices']=piv;Path('work/3499_eight_variable_reduced_model.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()))
# All original rank equations with substituted coordinates and integral scaling D.
K=json.loads(gzip.decompress(Path('work/3474_first_form_global_canonical_kernel.json.gz').read_bytes()));C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((fmpq_mpoly(cc,ctx)*U[k]for k,cc in enumerate(K['kernel_numerator'][row])),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
# Write only the defining ideal now; Pf reductions can use substitution of original polynomials instead of dense expansion.
for char in ['0','1009']:
 lines=['ring r=('+char+',x,y,t),('+','.join('v'+str(j)for j in remaining)+'),dp;','option(redSB);','ideal I='+','.join(map(str,quads))+';','int t0=timer;','ideal G=std(I);','print("EIGHT_GB_SIZE="+string(size(G)));','print("EIGHT_GB_VDIM="+string(vdim(G)));','print("EIGHT_GB_TIME="+string(timer-t0));','write("work/3499_GB_'+char+'.txt",G);','print("EIGHT_GB_COMPLETE");','quit;'];Path('work/3499_eight_variable_'+char+'.sing').write_text('\n'.join(lines)+'\n')
print('EIGHT_GB_SCRIPTS_READY',time.monotonic()-st,flush=True)
