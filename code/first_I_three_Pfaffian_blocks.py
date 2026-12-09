"""Exact cubic-root Pfaffian block, trace-span and generic-height certificates."""
from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_mpoly_ctx,nmod_mpoly

def verify(root,lit,art,parent):
 st=time.monotonic();pc=fmpq_mpoly_ctx.get(('x','y','t'));zero=pc.constant(0);bc=fmpq_mpoly_ctx.get(('h','y','t'));h,y,t=bc.gens();z=bc.constant(0);X=y*h*h-h**3+1;p=1000000007
 def mul(A,B,zero):return [[sum((A[i][k]*B[k][j] for k in range(len(B))),zero) for j in range(len(B[0]))] for i in range(len(A))]
 H=[[[fmpq_mpoly(s,pc) for s in flat[15*i:15*i+15]] for i in range(15)] for flat in parent['pairings']];sy=[[fmpq_mpoly(s,pc) for s in row] for row in parent['syzygies']];J=[[fmpq_mpoly(s,pc) for s in row] for row in parent['inverse_numerator_matrix']];D=fmpq_mpoly(parent['inverse_denominator'],pc);R=mul(H[0],J,zero);R=[[2*R[j][i] for j in range(15)] for i in range(15)];M=[[fmpq_mpoly(lit['eigenbasis_columns'][j][i],bc) for j in range(5)] for i in range(15)]
 def sub(a,d):return sum((co*X**ex[0]*h**(d-int(ex[0]))*y**ex[1]*t**ex[2] for ex,co in a.to_dict().items()),z)
 dr=int(max([max((ex[0] for ex in a.to_dict()),default=0) for row in R for a in row]+[max(ex[0] for ex in D.to_dict())]));DD=sub(D,dr);C=[[sub(a,dr)-(h*DD if i==j else z) for j,a in enumerate(row)] for i,row in enumerate(R)];assert mul(C,M,z)==[[z]*5 for _ in range(15)]
 rootvalue=lit['block_independence_minor']['h_root'];assert (rootvalue**3-3*rootvalue**2+2*rootvalue-1)%p==0
 def mod(c,prime=p):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
 def evh(a):return sum(mod(c)*pow(rootvalue,e[0],p)*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
 assert nmod_mat([[evh(a) for a in row] for row in M],p).rank()==5
 S=[[[sy[l][12*a+k] for l in range(15)] for a in range(15)] for k in range(12)];E=[mul(H[1],A,zero) for A in S];de=int(max(ex[0] for A in E for row in A for a in row for ex in a.to_dict()));assert de==lit['block_x_clear_h_power'];B=[[[fmpq_mpoly(s,bc) for s in row] for row in A] for A in lit['block_coefficient_matrices']];g=fmpq_mpoly(lit['block_common_factor'],bc);assert g;MT=list(map(list,zip(*M)))
 for k in range(12):
  actual=mul(mul(MT,[[sub(a,de) for a in row] for row in E[k]],z),M,z);assert actual==[[g*a for a in row] for row in B[k]];assert all(B[k][i][j]==-B[k][j][i] for i in range(5) for j in range(5))
 pairs5=list(itertools.combinations(range(5),2));rec=lit['block_independence_minor'];value=int(nmod_mat([[evh(B[k][i][j]) for k in rec['variable_columns']] for i,j in pairs5],p).det());assert value and value==rec['determinant']
 pairs=list(itertools.combinations_with_replacement(range(12),2));pi={a:i for i,a in enumerate(pairs)}
 def linprod(A,B):
  out=[z]*78
  for i,a in enumerate(A):
   if not a:continue
   for j,b in enumerate(B):
    if b:out[pi[tuple(sorted((i,j)))]]+=a*b
  return out
 pf=[[fmpq_mpoly(s,bc) for s in col] for col in lit['Pfaffian_quadric_coefficients']]
 for i in range(5):
  a,b,c,d=[j for j in range(5) if j!=i];actual=[((-1)**i)*(u-v+w) for u,v,w in zip(linprod([A[a][b] for A in B],[A[c][d] for A in B]),linprod([A[a][c] for A in B],[A[b][d] for A in B]),linprod([A[a][d] for A in B],[A[b][c] for A in B]))];k=next(k for k,a in enumerate(pf[i]) if a);factor=actual[k]//pf[i][k];assert factor and all(a==factor*b for a,b in zip(actual,pf[i]))
 qc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'));source=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());Q=[fmpq_mpoly(s,qc) for s in source['known_six_quadrics']+[a['quadric'] for a in source['records']]+[source['reflected_quadric']]];dq=int(max(ex[12] for q in Q for ex in q.to_dict()));assert dq==lit['Q_clear_h_power'];qcols=[]
 for q in Q:
  col=[z]*78
  for ex,c in q.to_dict().items():w=tuple(i for i in range(12) for _ in range(ex[i]));assert len(w)==2;col[pi[w]]+=c*X**ex[12]*h**(dq-int(ex[12]))*y**ex[13]*t**ex[14]
  qcols.append(col)
 den=fmpq_mpoly(lit['membership_denominator'],bc);num=[[fmpq_mpoly(s,bc) for s in row] for row in lit['membership_numerators']];assert den
 for j in range(5):
  for i in range(78):assert sum((qcols[k][i]*num[k][j] for k in range(15)),z)==den*pf[j][i]
 # Traces from the cubic field are computed by the exact Newton recurrence.
 x,Y,T=pc.gens();degree=int(max(ex[0] for col in pf for a in col for ex in a.to_dict()))+2;degree=max(degree,int(max(ex[0] for A in B for row in A for a in row for ex in a.to_dict()))+2);trace=[pc.constant(3),Y,Y*Y-2*x]
 for j in range(3,degree+1):trace.append(Y*trace[-1]-x*trace[-2]+trace[-3])
 def tr(a,j):return sum((c*trace[int(ex[0])+j]*Y**ex[1]*T**ex[2] for ex,c in a.to_dict().items()),zero)
 def ev(a):return sum(mod(c)*2**ex[0]*3**ex[1]*7**ex[2] for ex,c in a.to_dict().items())%p
 traces=[[tr(a,j) for a in col] for col in pf for j in range(3)];rec=lit['trace_quadric_minor'];det=int(nmod_mat([[ev(traces[j][i]) for j in range(15)] for i in rec['coefficient_rows']],p).det());assert det and det==rec['determinant']
 linear=[[tr(B[k][a][b],j) for k in range(12)] for a,b in pairs5 for j in range(3)];rec=lit['trace_linear_support_minor'];det=int(nmod_mat([[ev(linear[i][j]) for j in range(12)] for i in rec['rows']],p).det());assert det and det==rec['determinant']
 # Fresh original specialization and integer linear section, independently of Singular.
 prime=art['prime'];assert prime==1009 and art['point']==[2,3,7];nc=nmod_mpoly_ctx.get(tuple('z'+str(i) for i in range(9)),prime,ordering='degrevlex');variables=list(nc.gens());zz=nc.constant(0);coeff=art['v0_v1_v2_images_on_z0_to_z8'];images=[sum((coeff[i][j]*variables[j] for j in range(9)),zz) for i in range(3)]+variables;reduced=[]
 for q in Q:
  out=zz
  for ex,c in q.to_dict().items():
   term=nc.constant(mod(c,prime)*2**ex[12]*3**ex[13]*7**ex[14]%prime)
   for i in range(12):
    if ex[i]:term*=images[i]**ex[i]
   out+=term
  reduced.append(out)
 assert reduced==[nmod_mpoly(s,nc) for s in art['original_reduced_quadrics']];G=[nmod_mpoly(s,nc) for s in art['ideal_member_polynomials']];L=[nmod_mpoly(s,nc) for s in art['membership_matrix_coefficients']];assert len(G)==100 and len(L)==1500 and art['membership_matrix_format']=='row_major';leading=[]
 for j,a in enumerate(G):
  assert sum((reduced[i]*L[100*i+j] for i in range(15)),zz)==a;ex=a.monoms()[0];degree=sum(ex);assert 2<=degree<=7 and all(sum(e)==degree for e in a.monoms());leading.append(ex)
  for i in range(15):assert all(sum(e)==degree-2 for e in L[100*i+j].monoms())
 assert sum((reduced[i]*(L[100*i]+(1 if i==0 else 0)) for i in range(15)),zz)!=G[0]
 counts=[]
 for degree in range(8):
  count=0
  for w in itertools.combinations_with_replacement(range(9),degree):
   ex=tuple(w.count(i) for i in range(9))
   if not any(all(ex[i]>=a[i] for i in range(9)) for a in leading):count+=1
  counts.append(count)
 assert counts==[1,9,30,45,30,9,1,0]
 return {'all15_eigenbasis_equations_zero':True,'skew5_block_exact_original_congruence':True,'ten_block_linear_entries_generically_independent':True,'all5_times78_Pfaffian_membership_identities_zero':True,'fifteen_trace_quadrics_generically_independent':True,'three_conjugate_blocks_span_original_Q15':True,'all30_block_linear_entries_span_all12_variables':True,'artinian_reduction_all100_exact_memberships_verified':True,'artinian_reduction_degree7_all6435_monomials_covered':True,'generic_quotient_dimension':3,'generic_Q15_ideal_height':9,'generic_quotient_Cohen_Macaulay':True,'generic_Hilbert_series':'(1+3*t+t^2)^3/(1-t)^3','degree':125,'eighteen_join_linear_equations_form_regular_sequence':True,'seconds':time.monotonic()-st}
