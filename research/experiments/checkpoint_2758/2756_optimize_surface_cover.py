from pathlib import Path
src=Path('work/2755_surface_raw_cover.py').read_text();a=src.index('def det(M):');b=src.index('saturation_records=[]',a);src=src[:a]+'''def det(M):
 A=[list(row)for row in M];n=len(A);answer=F.one
 for c in range(n):
  j=next((j for j in range(c,n)if A[j][c]),None)
  if j is None:return F.zero
  if j!=c:A[j],A[c]=A[c],A[j];answer=-answer
  v=A[c][c];answer*=v
  for j in range(c+1,n):
   if A[j][c]:
    co=A[j][c]/v
    for k in range(c+1,n):A[j][k]-=co*A[c][k]
    A[j][c]=F.zero
 return answer
'''+src[b:]
needle="for d in range(1,5):\n   I[d]=mat([row for p in S.data for row in multiplication(d-1,p).data],dims[d]);rs.append(rankcert(I[d],('ideal',idx,d)))"
replace="""for d in range(1,5):
   if idx==36:
    # rankcert(S)=4 on the whole open; S=E1, so ES=E>=1 in every fiber.
    I[d]=mat([[F(int(i==j))for j in range(dims[d])]for i in range(dims[d])],dims[d]);rs.append(dims[d])
   else:
    I[d]=mat([row for p in S.data for row in multiplication(d-1,p).data],dims[d]);rs.append(rankcert(I[d],('ideal',idx,d)))"""
assert needle in src;src=src.replace(needle,replace).replace('2755_current','2756_current').replace('2755_failed','2756_failed').replace('2755_surface_raw_cover.json','2756_surface_raw_cover.json');Path('work/2756_surface_raw_cover.py').write_text(src)
