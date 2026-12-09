from pathlib import Path
import json,gzip,time,itertools,math
from flint import fmpq,fmpq_mat,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();d=json.load(open('work/5770_tau2_closed_model.json'));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));W=cx.gens();z=cx.constant(0);Q=[fmpq_mpoly(p,cx)for p in d['source_polynomials'][:15]];Phi=[fmpq_mpoly(p,cx)for p in d['source_polynomials'][15:]];assert len(Q)==len(Phi)==15;P=fmpq_mpoly(d['P'],cx);src=[q*W[i]*W[j]for q in Q for i in range(9)for j in range(i,9)]+Phi;target=[P*w for w in W];mons=sorted({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),4)});assert len(mons)==495;wh={ex:i for i,ex in enumerate(mons)};sv=[{wh[ex]:c for ex,c in p.to_dict().items()}for p in src];bv=[{wh[ex]:c for ex,c in p.to_dict().items()}for p in target];prime=1009

def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
AM=nmod_mat([[md(v.get(i,fmpq(0)))for i in range(495)]for v in sv],prime);R,r=AM.rref();rows=[next(j for j in range(495)if R[i,j])for i in range(r)];RT,rt=AM.transpose().rref();cols=[next(j for j in range(690)if RT[i,j])for i in range(rt)];assert r==rt;print('TAU2_SECOND_MACAULAY_SELECTION',r,time.monotonic()-st,flush=True);A=fmpq_mat(495,r);B=fmpq_mat(495,9)
for j,k in enumerate(cols):
 for i,c in sv[k].items():A[i,j]=c
for j,v in enumerate(bv):
 for i,c in v.items():B[i,j]=c
AA=fmpq_mat([[A[i,j]for j in range(r)]for i in rows]);BB=fmpq_mat([[B[i,j]for j in range(9)]for i in rows]);X=AA.solve(BB,algorithm='dixon');E=B-A*X;ER,er=E.rref();pv=[next(j for j in range(9)if ER[i,j])for i in range(er)];free=[j for j in range(9)if j not in pv];K=fmpq_mat(9,len(free))
for j,k in enumerate(free):
 K[k,j]=1
 for i,a in enumerate(pv):K[a,j]=-ER[i,k]
assert E*K==fmpq_mat(495,len(free));LR,lr=K.transpose().rref();L=fmpq_mat([[LR[i,j]for j in range(9)]for i in range(lr)]);Y=X*L.transpose();assert A*Y==B*L.transpose();print('TAU2_ADDITIONAL_LINEAR_COUNT',lr,time.monotonic()-st,flush=True);assert lr==4;point={'status':'PASS_TAU2_FOUR_FURTHER_ORIGINAL_LINEAR_NECESSITIES_ALL495ROWS','selected_source_columns':cols,'selected_monomial_rows':rows,'linear_forms':[[str(L[i,j])for j in range(9)]for i in range(4)],'Y':[[str(Y[i,j])for j in range(4)]for i in range(r)],'seconds':time.monotonic()-st}
with gzip.GzipFile('work/5772_tau2_four_linear_witness.json.gz','wb',mtime=0)as f:f.write(json.dumps(point,separators=(',',':')).encode())
pivs=[next(j for j in range(9)if L[i,j])for i in range(4)];frees=[j for j in range(9)if j not in pivs];small=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(5)));V=small.gens();zz=small.constant(0);sub=[None]*9
for j,k in enumerate(frees):sub[k]=V[j]
for i,k in enumerate(pivs):sub[k]=-sum((L[i,j]*sub[j]for j in frees),zz)
pols=[]
for p in Q+Phi+[P]:
 q=p.compose(*sub)
 if q:
  den=math.lcm(*(int(c.denominator)for c in q.to_dict().values()));q*=den;cont=math.gcd(*(abs(int(c))for c in q.to_dict().values()));q/=cont
 pols.append(q)
source=[str(q)for q in pols[:-1]if q];PP=str(pols[-1]);assert pols[-1]
for characteristic in [1009,0]:
 text='ring R='+str(characteristic)+',(zz,'+','.join('v'+str(i)for i in range(5))+'),dp;\noption(redSB);\nideal J='+',\n'.join(source)+',\n1-zz*('+PP+');\nideal G=slimgb(J);\nsize(G);\nG;\nquit;\n';Path('work/5772_tau2_five_free_'+str(characteristic)+'.sing').write_text(text)
Path('work/5772_tau2_five_free_model.json').write_text(json.dumps({'status':'EXACT_TAU2_FIVE_FREE_SOURCE_ALL_CANDIDATES_COVERED','nine_coordinate_pivots':pivs,'nine_coordinate_free':frees,'restricted9coordinates':list(map(str,sub)),'source_polynomials':source,'P':PP,'restricted12top':[str(fmpq_mpoly(p,cx).compose(*sub))for p in d['restricted12top']],'seconds':time.monotonic()-st},indent=2)+'\n');print('TAU2_FIVE_FREE_MODEL_READY',len(source),time.monotonic()-st,flush=True)
