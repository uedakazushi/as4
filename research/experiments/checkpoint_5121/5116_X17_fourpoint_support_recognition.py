exec(open('work/5115_X17_symmetric_projection_basepoints.py').read())
disc=v[4]*v[4]+4*v[3];H=IteratedQuadraticAlgebra(F,disc);zz=H.generator;root1=(H(v[4])+zz)/2;root2=(H(v[4])-zz)/2;imH=H(F(im))
pts=[[H.zero,H.one,imH,H.zero],[H.zero,H.one,-imH,H.zero],[H.one,H(v[0])*root1,H(v[3]),root1],[H.one,H(v[0])*root2,H(v[3]),root2]]
# Rows are the four covectors, so the relations in their dual generator basis are P R P^t.
rr=[[sum((pts[i][a]*pts[j][b]*H(R[4*a+b][q])for a in range(4)for b in range(4)if pts[i][a]and pts[j][b]),H.zero)for q in range(6)]for i in range(4)for j in range(4)]
assert all(not rr[4*i+i][q]for i in range(4)for q in range(6))
import itertools
pairs=list(itertools.combinations(range(4),2));sm=[[rr[4*i+j][q]+rr[4*j+i][q]for q in range(6)]for i,j in pairs]
def ech(rows):
 aa=[list(v)for v in rows];n,m=len(aa),len(aa[0]);rank=0;pc=[]
 for j in range(m):
  idx=next((i for i in range(rank,n)if full_norm(aa[i][j])),None)
  if idx is None:assert all(not aa[i][j]for i in range(rank,n));continue
  aa[rank],aa[idx]=aa[idx],aa[rank];iv=H.one/aa[rank][j];aa[rank]=[v*iv for v in aa[rank]]
  for i in range(n):
   if i!=rank and aa[i][j]:
    co=aa[i][j];aa[i]=[x-co*y for x,y in zip(aa[i],aa[rank])]
  pc.append(j);rank+=1
  if rank==n:break
 return aa[:rank],pc
red,pc=ech(list(map(list,zip(*sm))));assert len(pc)==5;free=next(j for j in range(6)if j not in pc);hh=[H.zero]*6;hh[free]=H.one
for row,j in zip(red,pc):hh[j]=-row[free]
assert all(not h or full_norm(h)for h in hh)
print('FOURPOINT_HYPERPLANE_SUPPORT',[pairs[j]for j,h in enumerate(hh)if h],flush=True)
def en(v):
 if hasattr(v,'p'):return[str(c)for c in A.K.vec(v.p)]
 return[en(v.a),en(v.b)]
Path('work/5116_X17_fourpoint_support_recognition.json').write_text(json.dumps({'support':[pairs[j]for j,h in enumerate(hh)if h],'extra_point_discriminant':en(disc),'points':[[en(x)for x in row]for row in pts],'new_relation_frame':[[en(x)for x in row]for row in rr],'symmetric_hyperplane_h':[en(x)for x in hh],'seconds':time.monotonic()-st},indent=2)+'\n')
