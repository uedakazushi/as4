from pathlib import Path
import json,gzip,itertools,time,math
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();s=json.load(open('work/6211_tau2_k2_small.json'));ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(5)));H=ctx.gens();Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];top=[fmpq_mpoly(t,ctx)for t in s['original12_final_kernel_images']];assert top[:5]==list(H)
plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];pc=fmpq_mpoly_ctx.get(('k','tau'));Pi=[]
for row in plane:
 rr=[]
 for e in row:
  den=fmpq_mpoly(e['d'],pc)(2,2);assert den;rr.append(fmpq_mpoly(e['n'],pc)(2,2)/den)
 Pi.append(rr)
E=fmpq_mat([[p.to_dict().get(tuple(int(a==j)for a in range(5)),0)for j in range(5)]for p in top]);A=fmpq_mat(Pi[:5]);assert E*A==fmpq_mat(Pi)and A.rank()==3
columns=[[A[i,j]for i in range(5)]for j in range(3)]
for j in range(5):
 if len(columns)==5:break
 v=[fmpq(int(i==j))for i in range(5)];M=fmpq_mat([[col[i]for col in columns+[v]]for i in range(5)])
 if M.rank()>len(columns):columns.append(v)
D=fmpq_mat([[col[i]for col in columns]for i in range(5)]);assert D.det();im=[sum((D[i,j]*H[j]for j in range(5)),ctx.constant(0))for i in range(5)];Qnew=[p.compose(*im)for p in Q]
mons=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),2)})
def V(p):return[p.to_dict().get(e,fmpq(0))for e in mons]
R,rank=fmpq_mat([V(p)for p in Qnew]).rref();assert rank==8
piv=[next(j for j in range(15)if R[i,j])for i in range(rank)];free=[j for j in range(15)if j not in piv]
def nf(p,R=R,piv=piv,free=free):
 v=V(p)
 for i,j in enumerate(piv):
  c=v[j]
  if c:v=[a-c*R[i,k]for k,a in enumerate(v)]
 return[v[j]for j in free]
L=[];consistent=True;diagnostics=[]
for i in range(3):
 aa=[];bb=[]
 for j in range(2):
  rhs=nf(H[i]*H[3+j]);a0=nf(H[3]*H[3+j]);a1=nf(H[4]*H[3+j])
  for c,u,v in zip(rhs,a0,a1):aa.append([u,v]);bb.append([c])
 M=fmpq_mat(aa);B=fmpq_mat(bb);RT,r=M.transpose().rref();rows=[next(j for j in range(14)if RT[a,j])for a in range(r)];assert r==2
 small=fmpq_mat([[M[a,b]for b in range(2)]for a in rows]);rhs=fmpq_mat([[B[a,0]]for a in rows]);sol=small.solve(rhs);good=M*sol==B;diagnostics.append({'coordinate':i,'consistent':good});consistent&=good;L.append([sol[j,0]for j in range(2)])
out={'status':'FIXED_Q8_CROSS_PRODUCT_GRAPH_NOT_FOUND','k':'2','tau':'2','plane_in_full_five_kernel_all12_rows':True,'plane_plus_complement_GL5':[[str(D[i,j])for j in range(5)]for i in range(5)],'graph_consistency':diagnostics}
if consistent:
 images=[H[i]+sum((L[i][j]*H[3+j]for j in range(2)),ctx.constant(0))for i in range(3)]+list(H[3:]);G=[p.compose(*images)for p in Qnew];RR,rr=fmpq_mat([V(p)for p in G]).rref();assert rr==8;pp=[next(j for j in range(15)if RR[i,j])for i in range(rr)];ff=[j for j in range(15)if j not in pp]
 assert all(not any(nf(H[i]*H[3+j],RR,pp,ff))for i in range(3)for j in range(2))
 planeforms=[];lineforms=[]
 for p in G:
  pa={e:c for e,c in p.to_dict().items()if not(e[3]or e[4])};pb={e:c for e,c in p.to_dict().items()if not any(e[:3])};planeforms.append(ctx.from_dict(pa));lineforms.append(ctx.from_dict(pb))
 pa=next(p for p in planeforms if p);pb=next(p for p in lineforms if p);rpa=fmpq_mat([V(p)for p in planeforms]).rank();rpb=fmpq_mat([V(p)for p in lineforms]).rank();assert rpa==rpb==1 and not any(nf(pa,RR,pp,ff))and not any(nf(pb,RR,pp,ff))
 out.update(status='PASS_FIXED_K2_TAU2_Q8_IDEAL_SPLITS_SIX_CROSS_PRODUCTS_ONE_PLANE_CONIC_AND_ONE_EXTRA_LINE_QUADRIC',graph_A_equals_L_B=[[str(v)for v in row]for row in L],plane_conic=str(pa),extra_line_quadric=str(pb),all_six_cross_products_in_original_Q8_span=True,all_Q8_in_cross_plus_plane_conic_plus_line_quadric_span=True,plane_and_line_block_ranks=[rpa,rpb],scope='Exactfixedκ2structureonly; suggestsnativeQQκlineargraphmethodforglobalopenbaseclassification. Noentirecurveconclusion.')
out['seconds']=time.monotonic()-st;Path('work/6245_tau2_fixed_plane_line_split.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
