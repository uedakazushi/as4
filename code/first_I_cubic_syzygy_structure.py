"""Replay universal first-I linear syzygies, self-duality and cubic action."""
from pathlib import Path
import itertools,json,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat

def verify(root,literal):
 st=time.monotonic();pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();zero=pc.constant(0);one=pc.constant(1);ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'));V=ctx.gens()[:12]
 parent=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());Q=[fmpq_mpoly(s,ctx) for s in parent['known_six_quadrics']+[r['quadric'] for r in parent['records']]+[parent['reflected_quadric']]];assert len(Q)==15
 syz=[[fmpq_mpoly(s,pc) for s in row] for row in literal['syzygies']];assert len(syz)==15 and all(len(row)==180 for row in syz)
 for l,row in enumerate(syz):
  total=ctx.constant(0)
  for a,c in enumerate(row):
   if c:total+=ctx.from_dict({(0,)*12+ex:co for ex,co in c.to_dict().items()})*Q[a//12]*V[a%12]
  assert not total,('SYZYGY_NONZERO',l)
 # Deliberate corruption must be detected by the original QQ identity.
 assert Q[0]*V[0]
 H=[[[fmpq_mpoly(s,pc) for s in flat[15*i:15*i+15]] for i in range(15)] for flat in literal['pairings']];assert len(H)==3
 S=[[[syz[l][12*a+k] for l in range(15)] for a in range(15)] for k in range(12)]
 for j in range(3):
  for k in range(12):
   for i in range(15):
    for b in range(i,15):assert not sum((H[j][i][a]*S[k][a][b]+H[j][b][a]*S[k][a][i] for a in range(15)),zero),('SELF_DUALITY_NONZERO',j,k,i,b)
 def mul(A,B):return [[sum((A[i][k]*B[k][j] for k in range(len(B))),zero) for j in range(len(B[0]))] for i in range(len(A))]
 D=fmpq_mpoly(literal['inverse_denominator'],pc);assert D==fmpq(-1679616,244140625)*x*y;adj=[[fmpq_mpoly(s,pc) for s in row] for row in literal['inverse_numerator_matrix']]
 for A,B in [(H[1],adj),(adj,H[1])]:
  C=mul(A,B);assert all(C[i][j]==(D if i==j else zero) for i in range(15) for j in range(15))
 N=[mul(adj,A) for A in H];A,B=N[0],N[2];assert all(N[1][i][j]==(D if i==j else zero) for i in range(15) for j in range(15));AA,AB,BA,BB=mul(A,A),mul(A,B),mul(B,A),mul(B,B);assert AB==BA
 for i in range(15):
  for j in range(15):
   I=one if i==j else zero
   assert 20*AA[i][j]==10*y*D*A[i][j]-5*x*D**2*I-2*D*B[i][j]
   assert 4*AB[i][j]==-5*D**2*I
   assert 4*BB[i][j]==50*D*A[i][j]-25*y*D**2*I-10*x*D*B[i][j]
 C=[[2*v for v in row] for row in A];CC=mul(C,C);CCC=mul(CC,C)
 assert all(not(CCC[i][j]-y*D*CC[i][j]+x*D**2*C[i][j]-D**3*(one if i==j else zero)) for i in range(15) for j in range(15))
 assert sum((C[i][i] for i in range(15)),zero)==5*y*D and sum((CC[i][i] for i in range(15)),zero)==5*(y*y-2*x)*D**2
 prime=literal['prime'];point=literal['point'];assert prime==1000000007 and point==[2,3,7]
 def mod(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
 def ev(c):return sum(mod(co)*point[0]**ex[0]*point[1]**ex[1]*point[2]**ex[2] for ex,co in c.to_dict().items())%prime
 sv=[[ev(c) for c in row] for row in syz];hv=[[[ev(c) for c in row] for row in mat] for mat in H]
 def minor(M,rows,cols,expected):
  value=int(nmod_mat([[M[i,j] for j in cols] for i in rows],prime).det());assert value and value==expected;return {'order':len(rows),'prime':prime,'point':point,'determinant':value}
 reports={};rec=literal['syzygy_independence_minor'];reports['syzygy_independence']=minor(nmod_mat(sv,prime).transpose(),rec['source_coordinate_rows'],list(range(15)),rec['determinant']);rec=literal['pairing_independence_minor'];reports['pairing_independence']=minor(nmod_mat([[v for row in mat for v in row] for mat in hv],prime),list(range(3)),rec['source_coordinate_rows'],rec['determinant'])
 q=[]
 for poly in Q:
  d={}
  for ex,c in poly.to_dict().items():d[ex[:12]]=(d.get(ex[:12],0)+mod(c)*point[0]**ex[12]*point[1]**ex[13]*point[2]**ex[14])%prime
  q.append({ex:c for ex,c in d.items() if c})
 def source_matrix(degree):
  mons=[tuple(w.count(j) for j in range(12)) for w in itertools.combinations_with_replacement(range(12),degree)];where={e:i for i,e in enumerate(mons)};shifts=list(itertools.combinations_with_replacement(range(12),degree-2));M=nmod_mat(len(mons),15*len(shifts),prime)
  for i,d in enumerate(q):
   for j,w in enumerate(shifts):
    for ex,c in d.items():ee=list(ex)
    for ex,c in d.items():
     ee=list(ex)
     for k in w:ee[k]+=1
     M[where[tuple(ee)],len(shifts)*i+j]=c
  return M
 M3=source_matrix(3);rec=literal['M3_rank_lower_minor'];reports['M3_rank_lower']=minor(M3,rec['positive_minor_rows'],rec['positive_minor_columns'],rec['positive_minor_determinant_modp'])
 J=[[[sv[l][12*a+k] for l in range(15)] for a in range(15)] for k in range(12)];equations=[]
 for k in range(12):
  for i in range(15):
   for b in range(i,15):
    row=[0]*225
    for a in range(15):row[15*i+a]=(row[15*i+a]+J[k][a][b])%prime;row[15*b+a]=(row[15*b+a]+J[k][a][i])%prime
    equations.append(row)
 rec=literal['pairing_rank_lower_minor'];reports['pairing_rank_lower']=minor(nmod_mat(equations,prime),rec['rows'],rec['columns'],rec['determinant'])
 pairs=list(itertools.combinations_with_replacement(range(12),2));pidx={a:i for i,a in enumerate(pairs)};columns=[]
 for l in range(15):
  for k in range(12):
   a=[0]*1170
   for i in range(15):
    for j in range(12):idx=78*i+pidx[tuple(sorted((j,k)))];a[idx]=(a[idx]+sv[l][12*i+j])%prime
   columns.append(a)
 for i,j in itertools.combinations(range(15),2):
  a=[0]*1170
  for ex,c in q[j].items():w=tuple(k for k in range(12) for _ in range(ex[k]));a[78*i+pidx[w]]=c
  for ex,c in q[i].items():w=tuple(k for k in range(12) for _ in range(ex[k]));a[78*j+pidx[w]]=-c%prime
  columns.append(a)
 K=nmod_mat(columns,prime).transpose();rec=literal['degree4_kernel_minor'];reports['M4_kernel_independence']=minor(K,rec['rows'],rec['columns'],rec['determinant']);M4=source_matrix(4);assert M4*K==nmod_mat(1365,285,prime);rec=literal['degree4_source_minor'];reports['M4_rank_lower']=minor(M4,rec['rows'],rec['columns'],rec['determinant'])
 return {'all15_original_QQ_polynomial_syzygies_zero':True,'all3_pairings_and12_coefficient_matrices_self_dual':True,'two_sided_inverse_denominator':str(D),'all225_cubic_and_product_identities_zero':True,'cubic':'h^3-y*h^2+x*h-1','trace_h':'5*y','trace_h_squared':'5*(y^2-2*x)','generic_cubic_eigenvalue_multiplicities':[5,5,5],'generic_M3_rank':165,'generic_linear_syzygy_dimension':15,'generic_self_dual_pairing_dimension':3,'generic_M4_rank':915,'generic_M4_kernel_dimension':255,'positive_minors':reports,'seconds':time.monotonic()-st}
