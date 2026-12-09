exec(open('work/explore596_full_pfaffian_generators.py').read().split('polys=[]')[0])
pCSS=pf(tuple(range(6)));RG,*gg=ring(list(symbols),s.QQ_I);ii=s.QQ_I.from_sympy(s.I);edges=[(a,b)for a in range(4)for b in range(4)if a!=b];pairs=list(combinations(range(4),2));Z=[]
for a,b in edges:
 k=pairs.index(tuple(sorted((a,b))));Z.append([(k,s.QQ_I.from_sympy(s.Rational(1,2))),(6+k,ii*(1 if a<b else-1))])
CG=[[e.set_ring(RG)for e in row]for row in C];W=[[sum((ca*cb*CG[j][k]for j,ca in Z[a]for k,cb in Z[b]),RG.zero)for b in range(12)]for a in range(12)];reverse=[edges.index((b,a))for a,b in edges]
for a,b in combinations(range(12),2):
 bar=RG.from_dict({mon:s.QQ_I.dtype(co.x,-co.y)for mon,co in W[a][b].items()});assert bar==W[reverse[a]][reverse[b]]
@lru_cache(None)
def wp(ix):
 if not ix:return RG.one
 return sum(((-1)**(k+1)*W[ix[0]][ix[k]]*wp(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),RG.zero)
polys=[];seen=set();hist={}
for ix in combinations(range(12),8):
 pp=wp(ix)
 for part in['x','y']:
  qq=RR.from_dict({mon:getattr(co,part)for mon,co in pp.items()if getattr(co,part)})
  if not qq:continue
  qq=qq.monic();key=tuple(qq.terms())
  if key not in seen:polys.append(qq);seen.add(key);hist[len(qq)]=hist.get(len(qq),0)+1
print('GENERATORS',len(polys),'TERMS',sum(len(pp)for pp in polys),'HIST',hist,'SECONDS',time.monotonic()-start,flush=True)
eqs=list(map(fmt,polys))+['h*('+fmt(pCSS)+')-1','g*z0*z1*z2*z9*z12*z13*z15*z16-1'];text='ring r=0,('+','.join(map(str,symbols))+',h,g),dp;\nideal J='+','.join(eqs)+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nif(size(G)==1 && G[1]==1){print("QQ_SPARSE_UNIT_PASS");}\nwrite("work/641_sparse_word_basis.txt",string(G));\nprint("COMPLETED");quit;\n';Path('work/641_sparse_word.sing').write_text(text)
