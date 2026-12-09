exec(open('work/audit492_boundary.py').read().split('for jk,e')[0])
from itertools import permutations
weights=[tuple(v)for v in D['weights']];lookup={v:j for j,v in enumerate(weights)};boundary={1,2,3,6,7,9,12,15,17};rep=set(json.loads(Path('work/487_9_8_generators.json').read_text())['representative']);per=None
for pp in permutations(range(4)):
 target={lookup[tuple(weights[j][pp[k]]for k in range(4))]for j in boundary}
 if target==rep:per=tuple(pp.index(j)for j in range(4));break
print('PERM',per,flush=True);sub[z[0]]=0;CC=C.subs(sub);H=s.zeros(12)
for j,(u,v)in enumerate(pairs):
 uu,vv=per[u],per[v];k=pairs.index(tuple(sorted((uu,vv))));H[k,j]=1;H[k+6,j+6]=1 if uu<vv else-1
CP=H*CC*H.T;ij=list(combinations(range(12),2));zp=[s.cancel(CP[ij[k][0],ij[k][1]])for k in D['free']];print('COEFFS',list(zip(range(18),zp)),flush=True)
N=s.Matrix([[s.sympify(v)for v in row]for row in D['N']]);V=N.T*s.Matrix(zp);re=s.zeros(12)
for v,(i,j)in zip(V,ij):re[i,j]=v;re[j,i]=-v
print('RECONSTRUCTION',re==CP,flush=True)
