from pathlib import Path
src=Path('work/2366_binary_Bfield_linear_membership.py').read_text();exec(compile(src[:src.index('records=[]')].replace('%3 in [0,1]','%3==0'),'work/2366_unit_setup','exec'))
begin_unit=time.monotonic();sources=[q for ix,q in allsource];indices=[list(ix)for ix,q in allsource];targets=targetsA;mons=sorted({m for q in sources+targets for m in q},key=lambda m:(-sum(m),m));mi={m:j for j,m in enumerate(mons)};rows=[{mi[m]:c for m,c in q.items()}for q in sources];rem=[{mi[m]:c for m,c in q.items()}for q in targets];pool=list(range(len(rows)));history=[{}for q in sources];basis=[];dag=[];alphas=[{}for q in targets];pivotnorms=[]
def complexity(co):
 if not co.b and not co.a.b:
  q=co.a.a;assert not q.imag
  if q.den==B.polynomial_one:
   degree=q.real.total_degree();return(0,0)if degree==0 else(1,degree)
  return(2,q.real.total_degree()+q.den.total_degree())
 return(3,0)
while any(rem):
 counts={}
 for i in pool:
  for j in rows[i]:counts[j]=counts.get(j,0)+1
 best=None
 for i in pool:
  for j,c in rows[i].items():
   cost=complexity(c)+((len(rows[i])-1)*(counts[j]-1),-sum(mons[j]))
   if best is None or cost<best[0]:best=(cost,i,j,c)
 assert best is not None,('NotinoriginalPfaffianrowspace',list(map(len,rem)));cost,i,col,piv=best;pivnorm=piv.norm().norm();assert pivnorm;pivotnorms.append(pivnorm);inv=F.one/piv;selected={j:c*inv for j,c in rows[i].items()};p=len(basis);basis.append(selected);dag.append({'source':i,'pivot':piv,'factors':dict(history[i])});pool.remove(i)
 for ii in pool:
  factor=rows[ii].get(col)
  if not factor:continue
  history[ii][p]=factor
  for j,c in selected.items():
   value=rows[ii].get(j,F.zero)-factor*c
   if value:rows[ii][j]=value
   elif j in rows[ii]:del rows[ii][j]
 for hidx,target in enumerate(rem):
  factor=target.get(col)
  if not factor:continue
  alphas[hidx][p]=factor
  for j,c in selected.items():
   value=target.get(j,F.zero)-factor*c
   if value:target[j]=value
   elif j in target:del target[j]
 if p%10==0:print('GLOBAL_UNIT_PIVOT',p,'COST',cost[:2],'REMAINING_TARGET_TERMS',list(map(len,rem)),'SECONDS',time.monotonic()-begin_unit,flush=True)
identities=[]
for hidx,target in enumerate(targets):
 alpha=dict(alphas[hidx]);coeff={}
 for p in reversed(range(len(basis))):
  c=alpha.get(p,F.zero)
  if not c:continue
  co=c/dag[p]['pivot'];i=dag[p]['source'];coeff[i]=coeff.get(i,F.zero)+co
  for j,b in dag[p]['factors'].items():alpha[j]=alpha.get(j,F.zero)-co*b
 total={}
 for i,c in coeff.items():
  if c:total=addpoly(total,scale(sources[i],c))
 assert total==target,('OriginalPflinidentity',hidx);print('ORIGINAL_F4_A_P_LINEAR_IDENTITY_PASS',hidx,'SOURCES',len(coeff),'SECONDS',time.monotonic()-begin_unit,flush=True);identities.append([[i,encode(c)]for i,c in coeff.items()if c])
report={'status':'PASS','scope':'ExactP*threeAlinearsoriginalPfaffianrowspaceoverprovenBfield;DlinearsfollowJ;2varresidualnecessityPENDING','source_indices':indices,'identities':identities,'pivot_count':len(basis),'pivot_norms_verified':len(pivotnorms),'elapsed_seconds':time.monotonic()-begin_unit};Path('work/2368_binary_Bfield_unit_witness.json.gz').write_bytes(gzip.compress(json.dumps(report,indent=2).encode(),9,mtime=0));print('PASS ORIGINAL_GENERIC_BFIELD_A_LINEAR_NECESSITY_UNIT_PIVOTS',report['pivot_count'],flush=True)
