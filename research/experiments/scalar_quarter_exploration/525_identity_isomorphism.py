exec(open('work/explore508_ten_relations.py').read().split("print('RELATIONS'")[0])
v=s.Symbol("v",nonzero=True);zt=[s.sympify(zz).subs(u,v)for zz in z];perm=[0,1,2,3];pairs=list(combinations(range(4),2));T=s.zeros(12)
for j,(a,b)in enumerate(pairs):
 aa,bb=perm[a],perm[b];k=pairs.index(tuple(sorted((aa,bb))));T[k,j]=1;T[k+6,j+6]=1 if aa<bb else -1
CP=T*C*T.T;free=D['free'];vals=[CP[a,b]for a,b in combinations(range(12),2)];zz=[s.factor(vals[k])for k in free];weights=D['weights'];edge={(w.index(2),w.index(0)):j for j,w in enumerate(weights)if w!=[1,1,1,1] and z[j]!=0};A={e:s.factor(zt[j]/zz[j])for e,j in edge.items()};print('A',A,flush=True)
(a,b)=next(e for e in A if e[::-1]in A);c2=s.factor(1/(A[a,b]*A[b,a]));tri=next((a,b,c)for a,b,c in permutations(range(4),3)if(a,b)in A and(b,c)in A and(c,a)in A);a,b,c=tri;c3=s.factor(1/(A[a,b]*A[b,c]*A[c,a]));c=s.factor(c3/c2);print('C',c,'C2',s.factor(c*c-c2),flush=True)
ds={0:s.Integer(1)}
while len(ds)<4:
 for (a,b),v in A.items():
  if b in ds and a not in ds:ds[a]=s.factor(c*v*ds[b])
  if a in ds and b not in ds:ds[b]=s.factor(ds[a]/(c*v))
print('DIAGONALS',ds,flush=True)
print('EDGE_CHECK',[s.factor(ds[a]/ds[b]-c*v)for(a,b),v in A.items()],flush=True)
scale=s.factor(c*s.prod(ds.values()));print('PURE_CHECK',[s.factor(zz[j]*s.prod(ds[k]**w[k]for k in range(4))-scale*zt[j])for j,w in enumerate(weights)],flush=True)
