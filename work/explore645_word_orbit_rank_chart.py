exec(open('work/explore639_word_frame_pfaffians.py').read().split('R,*tt=')[0])
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());weights=[tuple(orb[0].count(j)for j in range(4))for orb in orbits];normal_weights={tuple(D['weights'][j])for j in[3,6,7,17]};normal=[j for j,w in enumerate(weights)if w in normal_weights];assert len(normal)==4 and s.Matrix.hstack(*[s.Matrix(weights[j])for j in normal]).det()!=0
repeated=[j for j,w in enumerate(weights)if w!=(1,1,1,1)];indices=[j for j,w in enumerate(weights)if w==(1,1,1,1)]+[j for j in repeated if j not in normal];symbols=s.symbols(' '.join('t'+str(j)for j in indices));R,*variables=ring(list(symbols),s.QQ_I);mapping=dict(zip(indices,variables));ii=s.QQ_I.from_sympy(s.I);coef={}
for j,orb in enumerate(orbits):
 value=R.one if j in normal else mapping[j]
 for k,w in enumerate(orb):coef[w]=(-ii)**k*value
edges=[(a,b)for a,b in product(range(4),repeat=2)if a!=b];W=[[coef.get(a+b,R.zero)for b in edges]for a in edges];assert all(W[a][b]==-W[b][a]for a,b in product(range(12),repeat=2));pairs=list(combinations(range(4),2));rows=[[edges.index((a,b)),edges.index((b,a))]for a,b in pairs];A=[[sum((W[a][b]for a in rows[j]for b in rows[k]),R.zero)for k in range(6)]for j in range(6)]
@lru_cache(None)
def wp(ix):
 if not ix:return R.one
 return sum(((-1)**(k+1)*W[ix[0]][ix[k]]*wp(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),R.zero)
@lru_cache(None)
def ap(ix):
 if not ix:return R.one
 return sum(((-1)**(k+1)*A[ix[0]][ix[k]]*ap(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),R.zero)
def fmt(poly):
 parts=[]
 for mon,co in poly.terms():
  aa,bb=str(co.x),str(co.y)
  cc='('+aa+'+'+bb+'*ii)'if co.y else aa
  parts.append(cc+''.join('*'+str(v)+('^'+str(n)if n>1 else'')for v,n in zip(symbols,mon)if n))
 return'+'.join(parts).replace('+-','-')or'0'
polys=[wp(ix).monic()for ix in combinations(range(12),8)if wp(ix)];p=ap(tuple(range(6)));assert p
qs=list(map(fmt,polys))+['h*('+fmt(p)+')-1','g*'+'*'.join('t'+str(j)for j in repeated if j not in normal)+'-1'];text='ring r=(0,ii),('+','.join(map(str,symbols))+',h,g),dp;\nminpoly=ii^2+1;\nideal J='+','.join(qs)+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nif(size(G)==1 && G[1]==1){print("WORD_QI_UNIT_PASS");}\nwrite("work/645_word_orbit_basis.txt",string(G));\nprint("COMPLETED");quit;\n';Path('work/645_word_orbit.sing').write_text(text);report={'normalization':normal,'normalization_weights':[weights[j]for j in normal],'variables':indices,'coefficients':'QQ(i),i²+1=0','eight_Pfaffian_count':len(polys),'total_terms':sum(len(pp)for pp in polys),'CSS_Pfaffian':str(p.as_expr()),'seconds':time.monotonic()-start};Path('work/645_word_orbit_generation.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','645_word_orbit.sing').replace('596_full_pfaffian_solve.log','645_word_orbit.log').replace('596_solve_report.json','645_solve_report.json').replace("'field_characteristic':1009","'coefficient_field':'QQ(i)'"))
