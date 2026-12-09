exec(open('work/677_probe_finite_projection_rank.py').read().split("for char in (1009,0):")[0])
charts=[]
for no,mon in enumerate(p):
 inds=[j for j,e in enumerate(mon)if e];assert len(inds)==3 and all(mon[j]==1 for j in inds)
 W=s.Matrix.hstack(*[s.Matrix(weights[j])for j in inds]);rank=W.rank();inds=[inds[j]for j in W.rref()[1]]
 def sub(q):
  out=R.zero
  for mm,co in q.items():out+=R.from_dict({tuple(0 if j in inds else e for j,e in enumerate(mm)):co})
  return out
 equations={}
 for qq in gens.values():
  q=sub(qq)
  if q:q=q.monic();equations[tuple(q.terms())]=q
 pp=sub(p);used=[str(x)for j,x in enumerate(v)if j not in inds]+['h'];prefix=f'work/683_curv211_chart{no}'
 for char in (1009,0):
  script='ring r='+str(char)+',('+','.join(used)+'),dp;\nideal J='+','.join(str(q).replace('**','^')for q in equations.values())+',h*('+str(pp).replace('**','^')+')-1;\nideal G=slimgb(J);print("SIZE");size(G);print("DIM");dim(G);write("'+prefix+'_'+str(char)+'_basis.txt",string(G));print("COMPLETED");quit;\n'
  Path(prefix+'_'+str(char)+'.sing').write_text(script)
 charts.append({'case':no,'normalized_nonzero_coordinates':inds,'torus_rank':rank,'pfaffian_monomial':list(mon),'equations':len(equations)})
Path('work/683_curv211_charts.json').write_text(json.dumps(charts,indent=2)+'\n');print('CHARTS_GENERATED',len(charts),flush=True)
