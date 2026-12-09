from pathlib import Path
import json,gzip,time,itertools,math
from flint import fmpq,fmpq_mat,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();d=json.load(open('work/5818_minusone_tau2_closed_model.json'));n=9;cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(n)));Q=[fmpq_mpoly(p,cx)for p in d['source_polynomials'][:15]];Phi=[fmpq_mpoly(p,cx)for p in d['source_polynomials'][15:]];P=fmpq_mpoly(d['P'],cx);top=[fmpq_mpoly(p,cx)for p in d['restricted12top']];assert len(Q)==len(Phi)==15;rounds=[]
for step in range(5):
 W=cx.gens();z=cx.constant(0);src=[q*W[i]*W[j]for q in Q for i in range(n)for j in range(i,n)]+Phi;target=[P*w for w in W];mons=sorted({tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),4)});wh={ex:i for i,ex in enumerate(mons)};sv=[{wh[ex]:c for ex,c in p.to_dict().items()}for p in src];bv=[{wh[ex]:c for ex,c in p.to_dict().items()}for p in target];nr=len(mons);prime=1009
 def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
 AM=nmod_mat([[md(v.get(i,fmpq(0)))for i in range(nr)]for v in sv],prime);R,r=AM.rref();rows=[next(j for j in range(nr)if R[i,j])for i in range(r)];RT,rt=AM.transpose().rref();cols=[next(j for j in range(len(src))if RT[i,j])for i in range(rt)];assert r==rt;A=fmpq_mat(nr,r);B=fmpq_mat(nr,n)
 for j,k in enumerate(cols):
  for i,c in sv[k].items():A[i,j]=c
 for j,v in enumerate(bv):
  for i,c in v.items():B[i,j]=c
 AA=fmpq_mat([[A[i,j]for j in range(r)]for i in rows]);BB=fmpq_mat([[B[i,j]for j in range(n)]for i in rows]);X=AA.solve(BB,algorithm='dixon');E=B-A*X;ER,er=E.rref();pv=[next(j for j in range(n)if ER[i,j])for i in range(er)];free=[j for j in range(n)if j not in pv];K=fmpq_mat(n,len(free))
 for j,k in enumerate(free):
  K[k,j]=1
  for i,a in enumerate(pv):K[a,j]=-ER[i,k]
 assert E*K==fmpq_mat(nr,len(free));LR,lr=K.transpose().rref();L=fmpq_mat([[LR[i,j]for j in range(n)]for i in range(lr)]);Y=X*L.transpose();assert A*Y==B*L.transpose();print('TAU2_ITERATED_PL_LINEAR_CLOSURE','round',step,'n',n,'rank',r,'monrows',nr,'newL',lr,'sec',time.monotonic()-st,flush=True)
 out={'old_free_dimension':n,'all_degree4_rows':nr,'selected_source_columns':cols,'selected_monomial_rows':rows,'linear_forms':[[str(L[i,j])for j in range(n)]for i in range(lr)],'Y':[[str(Y[i,j])for j in range(lr)]for i in range(r)]};rounds.append(out)
 if not lr:break
 pivs=[next(j for j in range(n)if L[i,j])for i in range(lr)];frees=[j for j in range(n)if j not in pivs];nf=len(frees);small=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(nf)));V=small.gens();zz=small.constant(0);sub=[None]*n
 for j,k in enumerate(frees):sub[k]=V[j]
 for i,k in enumerate(pivs):sub[k]=-sum((L[i,j]*sub[j]for j in frees),zz)
 out.update(pivot_columns=pivs,free_columns=frees,substitution=list(map(str,sub)))
 Q=[p.compose(*sub)for p in Q];Phi=[p.compose(*sub)for p in Phi];P=P.compose(*sub);top=[p.compose(*sub)for p in top];cx=small;n=nf
 # Normalize each polynomial only by a nonzero rational unit.
 def primitive(p):
  if not p:return p
  den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;cont=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/cont
 Q=list(map(primitive,Q));Phi=list(map(primitive,Phi));P=primitive(P)
 if n<=5:break
with gzip.GzipFile('work/5819_minusone_tau2_iterated_linear_witness.json.gz','wb',mtime=0)as f:f.write(json.dumps({'status':'PASS_ITERATED_EXACT_ORIGINAL_P_LINEAR_MEMBERSHIP','rounds':rounds,'seconds':time.monotonic()-st},separators=(',',':')).encode())
model={'status':'EXACT_TAU2_ITERATED_REDUCED_SOURCE_ALL_ORIGINAL_CANDIDATES_COVERED','free_dimension':n,'quadrics':list(map(str,Q)),'border_Phi':list(map(str,Phi)),'P':str(P),'restricted12top':list(map(str,top)),'seconds':time.monotonic()-st};Path('work/5819_minusone_tau2_reduced_model.json').write_text(json.dumps(model,indent=2)+'\n')
for characteristic in [1009,0]:
 source=[str(q)for q in Q+Phi if q];text='ring R='+str(characteristic)+',(zz,'+','.join('w'+str(i)for i in range(n))+'),dp;\noption(redSB);\nideal J='+',\n'.join(source)+',\n1-zz*('+str(P)+');\nideal G=slimgb(J);\nsize(G);\nG;\nquit;\n';Path('work/5819_minusone_tau2_reduced_'+str(characteristic)+'.sing').write_text(text)
print('TAU2_REDUCED_MODEL_READY','n',n,'rounds',len(rounds),time.monotonic()-st,flush=True)
