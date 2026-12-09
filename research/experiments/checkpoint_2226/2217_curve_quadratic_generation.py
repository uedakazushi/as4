from pathlib import Path
ns={};exec(Path('work/2213_curve_native_prescribed.py').read_text().rsplit('\nresult=certify',1)[0],ns);globals().update(ns)
import itertools
# Complement to the six prescribed quadratic representatives; the ten projections form a relation basis.
free=[j for j in range(16)if j not in [6,7,0,5,3,10]];RR=eye(16);relations=[]
for j in free:
 rr=[(F.one if j==k else F.zero)-sum((coords[2].data[j][a]*L2.data[a][k]for a in range(6)),F.zero)for k in range(16)];relations.append(rr)
R2=mat(relations,16);assert(R2*coords[2]).is_zero()
def pivots(data,ncols):
 A=[row[:]for row in data];rank=0;out=[]
 for j in range(ncols):
  choice=next((i for i in range(rank,len(A))if A[i][j]),None)
  if choice is None:continue
  A[rank],A[choice]=A[choice],A[rank];iv=pow(A[rank][j],-1,prime);A[rank]=[co*iv%prime for co in A[rank]]
  for i in range(len(A)):
   if i==rank:continue
   co=A[i][j]
   if co:A[i]=[(a-co*b)%prime for a,b in zip(A[i],A[rank])]
  out.append(j);rank+=1
  if rank==len(A):break
 return out
def det_square(M):
 A=[row[:]for row in M.data];det=F.one
 for j in range(M.cols):
  choice=next((i for i in range(j,M.rows)if A[i][j]),None)
  if choice is None:return F.zero
  if choice!=j:A[j],A[choice]=A[choice],A[j];det=-det
  pp=A[j][j];det*=pp
  for i in range(j+1,M.rows):
   if not A[i][j]:continue
   cc=A[i][j]/pp
   A[i]=[a-cc*b for a,b in zip(A[i],A[j])]
 return det
records=[]
for n,rank in [(3,20),(4,15),(5,4)]:
 width=[1,4,6,4,1][n-1]*4;rows=[]
 for rep in reps[n-2]:
  for relation in R2.data:
   rr=[F.zero]*width
   for word,pc in rep.items():
    for i,j in itertools.product(range(4),repeat=2):
     co=pc*relation[4*i+j]
     if co:
      for k,x in enumerate(coords[n-1].data[4*word+i]):rr[4*k+j]+=co*x
   rows.append(rr)
 M=Matrix(rows,width,F)
 if n<5:
  Q=mat([[sum((pc*coords[n].data[4*word+j][k]for word,pc in rep.items()),F.zero)for k in range([1,4,6,4,1][n])]for rep in reps[n-1]for j in range(4)], [1,4,6,4,1][n]);assert(M*Q).is_zero()
 print('QUADRATIC_GENERATION_MATRIX',n,M.rows,M.cols,'target',rank,flush=True);sm=[[sample(co)for co in row]for row in M.data];overall=None;witness=[]
 for shift in range(min(M.rows,30)):
  order=list(range(shift,M.rows))+list(range(shift));ss=[sm[j]for j in order];rr0=pivots([list(row)for row in zip(*ss)],M.rows);rr=[order[j]for j in rr0];assert len(rr)==rank;cc=pivots([sm[j]for j in rr],M.cols);assert len(cc)==rank;dd=det_square(M.extract(rr,cc));assert dd and not dd.b;gg=dd.a;pp=gg.real*gg.real+gg.imag*gg.imag
  while pp.total_degree()>0:
   common=pp.gcd(gpoly)
   if common.total_degree()==0:break
   pp=pp//common
  pp=pp/pp.leading_coefficient();new=pp if overall is None else overall.gcd(pp)
  if overall is None or new.total_degree()<overall.total_degree():
   overall=new;witness.append({'rows':rr,'cols':cc,'minor':str(K0.to_sympy(gg)),'stripped_norm':str(K0.to_sympy(K0.from_sympy(s.Integer(1))))if not pp.total_degree()else str(pp)});print('MINOR_GCD_DEGREE',n,shift,overall.total_degree(),flush=True)
  if overall.total_degree()==0:break
 assert overall.total_degree()==0,('UNRESOLVED_BAD_FIBERS',n,str(overall));records.append({'degree':n,'shape':[M.rows,M.cols],'rank':rank,'minor_witnesses':witness});Path('work/2217_curve_quadratic_generation.json').write_text(json.dumps(records,indent=2)+'\n')
print('UNIFORM_ORIGINAL_QUADRATIC_DUAL_14641_GENERATION_PASS',flush=True)
