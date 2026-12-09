from pathlib import Path
exec(compile(Path('work/3389_half_apolar_GF_filtration.py').read_text().split('ideals={}')[0],'half_apolar_coordinates_GF','exec'))
points=[tuple(r['p'])for r in json.loads(Path('work/3389_half_apolar_GF_filtration.json').read_text())['points']];spaces=[nmod_mat(0,4,prime)];labels=[[]];lookup={(0,):0}
def signature(M):return(M.nrows(),)+tuple(map(int,M.entries()))
lookup={signature(spaces[0]):0}
for mask in range(1,1<<len(points)):
 ids=[j for j in range(len(points))if mask>>j&1];M=rb(nmod_mat([points[j]for j in ids],prime));sig=signature(M)
 if sig not in lookup:lookup[sig]=len(spaces);spaces.append(M);labels.append(ids)
full=next(i for i,M in enumerate(spaces)if M.nrows()==4);ideals={};anns={}
for idx,U in enumerate(spaces):
 ideal={0:nmod_mat(0,1,prime)}
 for n in range(1,5):
  products=[]
  for word in words[n-1]:
   for ur in range(U.nrows()):products.append([sum(int(U[ur,k])*int(coords[n][4*word+k,j])for k in range(4))%prime for j in range(dims[n])])
  ideal[n]=rb(nmod_mat(products,prime))if products else nmod_mat(0,dims[n],prime)
 ideals[idx]=ideal
 for n in range(1,5):
  N,dim=ideal[n].nullspace();anns[idx,n]=nmod_mat([[int(N[i,j])for j in range(dim)]for i in range(N.nrows())],prime)
valid={i:[]for i in range(1,len(spaces))}
for smaller,J in enumerate(spaces):
 for letter,p in enumerate(points):
  U=rb(nmod_mat([[int(J[i,j])for j in range(4)]for i in range(J.nrows())]+[list(p)],prime))
  if U.nrows()!=J.nrows()+1:continue
  idx=lookup.get(signature(U))
  if idx is None:continue
  eqs=[];cdims=[]
  for n in range(4):
   mul=nmod_mat([[sum(p[k]*int(coords[n+1][4*word+k,j])for k in range(4))%prime for j in range(dims[n+1])]for word in words[n]],prime);eq=mul*anns[smaller,n+1];eqs.append(eq);cdims.append(dims[n]-eq.rank())
  if cdims[0]!=0:continue
  N,dim=eqs[1].transpose().nullspace();K=rb(nmod_mat([[int(N[i,j])for i in range(4)]for j in range(dim)],prime));target=lookup.get(signature(K))
  if target is None:continue
  if all(ideals[target][n].nrows()==cdims[n]and not any((ideals[target][n]*eqs[n]).entries())for n in range(4))and ideals[target][4].nrows()==1:valid[idx].append((smaller,letter,target))
allowed=set(range(len(spaces)))
while True:
 new={0}|{i for i in allowed if i and any(j in allowed and k in allowed for j,x,k in valid[i])}
 if new==allowed:break
 allowed=new
chosen={i:next(v for v in valid[i]if v[0]in allowed and v[2]in allowed)for i in allowed if i};needed={full};todo=[full]
while todo:
 i=todo.pop()
 if i==0 or i not in chosen:continue
 for j in [chosen[i][0],chosen[i][2]]:
  if j not in needed:needed.add(j);todo.append(j)
rec={'status':'FINITE_GF_POINT_SPAN_KOSZUL_FILTRATION_DISCOVERY_NOT_CHAR0_AS_PROOF','prime':prime,'rho':point,'point_vectors':points,'point_span_count':len(spaces),'full_space_id':full,'filtration_found':full in allowed,'needed_ideals':sorted(needed),'spaces':{str(i):labels[i]for i in needed},'table':{str(i):chosen[i]for i in needed if i in chosen},'all_allowed':sorted(allowed),'seconds':time.monotonic()-start};Path('work/3391_half_point_span_filtration_GF.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('POINT_SPAN_FILTRATION',rec,time.monotonic()-start,flush=True)
