from pathlib import Path
s=Path('work/4526_commutative_polynomial_vectors.py').read_text();s=s.replace('4526_commutative_vectors','4553_pure_replay');s=s.replace("src=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));D=json.load(open('work/4508_discriminant_mu3_sources.json'))", "import sys\nsys.path.insert(0,'code');from discriminant_curve_sources import fresh_discriminant_sources\nfresh=fresh_discriminant_sources(Path('.'));src=fresh['context'];D={'Q':list(map(str,fresh['Q'])),'Pf':list(map(str,fresh['Pf'])),'P':str(fresh['P'])}")
a=s.index(" path=OUT/('d'");b=s.index(' for row in rows:',a)
replacement=''' expected=json.load(open('work/4542_logged_allclosed_cover_inventory.json'));allowed={tuple(r['coefficients'])for r in expected['all_distinct_factors']};seen=set();calls=[0]
 def bad(poly):
  if not poly or poly.degree()<=0:return
  poly=poly/poly.leading_coefficient();key=tuple(map(str,poly.coeffs()))
  if key in seen:return
  seen.add(key);co,fs=poly.factor();reconstructed=fmpq_poly([co])
  for f,e in fs:
   reconstructed=reconstructed*f**e;assert tuple(map(str,(f/f.leading_coefficient()).coeffs()))in allowed,('UNLOGGED_FACTOR',degree,str(f))
  assert reconstructed==poly;calls[0]+=1
 def primitive(col):
  if not col:return
  h=next(iter(col.values()))
  for p in col.values():
   h=h.gcd(p)
   if h.degree()==0:break
  h=h/h.leading_coefficient();bad(h)
  for j in list(col):col[j]=ed(col[j],h)
  scalar=col[min(col)].leading_coefficient()
  for j in list(col):col[j]=col[j]/scalar
 cols=[dict(row)for row in rows];incidence=[set()for _ in range(ncols)]
 for j,col in enumerate(cols):
  primitive(col)
  for i in col:incidence[i].add(j)
 transcript=[tuple(map(int,line.split()))for line in Path('work/4526_commutative_vectors/d'+str(degree)+'_run0_pivots.txt').read_text().splitlines()[1:]]
 print('FRESH_PURE_REPLAY_READY',degree,len(cols),ncols,'sec',time.monotonic()-start,flush=True)
 for step,(key,rk)in enumerate(transcript):
  pivot=cols[key];assert pivot and rk in pivot;p=pivot[rk];bad(p)
  for j in list(incidence[rk]):
   if j==key:continue
   col=cols[j];a=col[rk];h=p.gcd(a);p1=ed(p,h);a1=ed(a,h)
   if p1!=o:
    for rr in list(col):col[rr]=col[rr]*p1
   for rr,b in pivot.items():
    v=col.get(rr,z)-a1*b
    if v:col[rr]=v;incidence[rr].add(j)
    elif rr in col:del col[rr];incidence[rr].discard(j)
   assert rk not in col;primitive(col)
  for rr in pivot:incidence[rr].remove(key)
  cols[key]={}
  if(step+1)%50==0:print('PURE_ACTUAL_QQ_POLYNOMIAL_PIVOTS',degree,step+1,time.monotonic()-start,flush=True)
 assert not any(cols);rec=json.loads(gzip.decompress(Path('work/4526_commutative_vectors/d'+str(degree)+'_coordinates.json.gz').read_bytes()));free=rec['free_columns'];width=len(free);assert len(transcript)==ncols-width
 def dec(cs):return fmpq_poly(list(map(fmpq,cs)))
 co={j:Vec([dec(rec['coordinates'][j]['n'].get(str(k),[]))for k in range(width)],dec(rec['coordinates'][j]['d']))for j in range(ncols)}
 print('ALL_SOURCE_RELATIONS_REPLAYED_BY_D_UNITS',degree,len(transcript),'distinct_bad',len(seen),time.monotonic()-start,flush=True)
'''
s=s[:a]+replacement+s[b:];s=s.replace("'rank':len(pivots)","'rank':len(transcript)")
s=s.replace('4526_commutative_polynomial_vectors.json','4553_pure_unit_replay.json');Path('work/4553_pure_unit_replay.py').write_text(s)
