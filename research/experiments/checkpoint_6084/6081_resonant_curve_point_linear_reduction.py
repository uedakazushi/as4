from pathlib import Path
import json,itertools,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,nmod_mat
source=Path('work/6074_original_Pf_membership_coefficient_wall_point_ranks.py').read_text();prefix=source[:source.index('for k,t in[(8,9)')];ns={};exec(compile(prefix,'work/6074_original_Pf_membership_coefficient_wall_point_ranks.py','exec'),ns);columns,rows,where=ns['columns'],ns['rows'],ns['where'];prime=1009;k,t=8,893;start=time.monotonic();powers={};A=[]
for col in columns:
 v=[0]*len(rows)
 for r,dd in col.items():
  co=0
  for e,c in dd.items():
   if e not in powers:powers[e]=pow(k,e&255,prime)*pow(t,(e>>8)&255,prime)%prime
   co+=c*powers[e]
  v[where[r]]=co%prime
 A.append(v)
aug=[row+[0]*9 for row in A[:708]]+[row+[int(i==j)for i in range(9)]for j,row in enumerate(A[708:])];R,rank=nmod_mat(aug,prime).rref();linears=[[int(R[i,495+j])for j in range(9)]for i in range(rank)if all(not R[i,h]for h in range(495))];L,lr=nmod_mat(linears,prime).rref();assert lr==5;piv=[next(j for j in range(9)if L[i,j])for i in range(lr)];free=[j for j in range(9)if j not in piv];pc=fmpz_mpoly_ctx.get(tuple('z'+str(i)for i in range(4)));Z=pc.gens();zero=pc.constant(0);images=[(-sum((int(L[piv.index(j),f])*Z[free.index(f)]for f in free),zero)if j in piv else Z[free.index(j)])for j in range(9)]
def reduceco(p):return pc.from_dict({e:int(c)%prime for e,c in p.to_dict().items()if int(c)%prime})
def restrict_vector(vec):
 out=zero
 for row,co in zip(rows,vec):
  if not co:continue
  p=pc.constant(co)
  for j,img in enumerate(images):
   e=(row>>(4*j))&15
   if e:p=reduceco(p*img**e)
  out=reduceco(out+p)
 return out
wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));orig=json.load(open('work/5889_double_surface_conditional_model.json'))
def restrict_text(text):
 out=zero
 for ex,co in fmpq_mpoly(text,wc).to_dict().items():
  c=int(co.numerator)%prime*pow(int(co.denominator)%prime,-1,prime)*pow(k,int(ex[9]),prime)*pow(t,int(ex[10]),prime)%prime
  p=pc.constant(c)
  for j,e in enumerate(ex[:9]):
   if e:p=reduceco(p*images[j]**int(e))
  out=reduceco(out+p)
 return out
Q=[restrict_text(text)for text in orig['quadrics']];P=restrict_text(orig['P']);M3=sorted({tuple(w.count(i)for i in range(4))for w in itertools.combinations_with_replacement(range(4),3)});v3=[reduceco(q*z)for q in Q for z in Z];AA=[[int(p.to_dict().get(m,0))%prime for m in M3]for p in v3];PP=[int(P.to_dict().get(m,0))%prime for m in M3];r3=nmod_mat(AA,prime).rank();aug3=nmod_mat(AA+[PP],prime).rank();Phi=[restrict_vector(row)for row in A[675:708]];report={'status':'FINITE_POINT_FIVE_LINEAR_REDUCTION_ONLY_NOT_GENERIC_CURVE_PROOF','prime':prime,'point':[k,t],'necessary_P_linear_rows':[[int(L[i,j])for j in range(9)]for i in range(lr)],'pivots':piv,'free':free,'quadrics':list(map(str,Q)),'P':str(P),'Pf33':list(map(str,Phi)),'Q_cubic_rank':r3,'with_P_cubic_rank':aug3,'P_in_Q_times_linear_at_point':r3==aug3,'seconds':time.monotonic()-start};Path('work/6081_resonant_curve_point_linear_reduction.json').write_text(json.dumps(report,indent=2)+'\n');text='ring R=1009,(zz,z0,z1,z2,z3),dp;\nideal I='+',\n'.join(map(str,Q+Phi))+',\n1-zz*('+str(P)+');\nideal G=slimgb(I);\nprint("FIVE_LINEAR_POINT_SIZE");size(G);G;quit;\n';Path('work/6081_resonant_curve_point_linear_reduction.sing').write_text(text);print(report['status'],'Q3rank',r3,'withP',aug3,'Pterms',len(P),'free',free,'seconds',report['seconds'],flush=True)
