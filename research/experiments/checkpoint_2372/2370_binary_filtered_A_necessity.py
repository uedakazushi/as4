from pathlib import Path
src=Path('work/2366_binary_Bfield_linear_membership.py').read_text();exec(compile(src[:src.index('records=[]')].replace('%3 in [0,1]','%3==0'),'work/2366_filtered_setup','exec'))
from flint import fmpq
begin_filter=time.monotonic();sy=json.loads(gzip.decompress(Path('work/2369_Bzero_polynomial_syzygies.json.gz').read_bytes()));bw=json.loads(gzip.decompress(Path('work/2363_Bzero_polynomial_D3_witness.json.gz').read_bytes()));orig=[q for ix,q in allsource];orig_ix=[list(ix)for ix,q in allsource];assert orig_ix==sy['original_indices'];lookup={tuple(ix):j for j,ix in enumerate(orig_ix)};constants=[s.Rational(c)for c in sy['normalizing_constants']];normalized=[scale(q,F(B(1/c)))for q,c in zip(orig,constants)];low=[{m:c for m,c in q.items()if sum(m)<4}for q in normalized]
def polycoef(coeff):return F(B(sum(s.Rational(c)*t**j for j,c in enumerate(coeff))))
sycoeff=[{j:polycoef(coeff)for j,coeff in identity}for identity in sy['syzygies']];sources=[]
for identity in sycoeff:
 q={}
 for j,c in identity.items():q=addpoly(q,scale(low[j],c))
 assert all(sum(m)<=3 for m in q);sources.append(q)
# The four already-verified Bzero P*A identities cancel exactly the leading degree.
ww=[]
for identity in bw['identities']:
 row={}
 for source,c in identity:
  ix,power=bw['source_metadata'][source];j=lookup[tuple(ix)];row[j]=row.get(j,F.zero)+F(B(s.Rational(c)*t**power))
 ww.append(row)
lowcomb=[]
for identity in ww:
 q={}
 for j,c in identity.items():q=addpoly(q,scale(low[j],c))
 lowcomb.append(q)
Plow={m:c for m,c in Ppoly.items()if sum(m)<=2};targets=[]
for i,j in enumerate([0,4,7]):
 L=addpoly(var(j),scale(var(11),-Fs[j]));q=addpoly(mulpoly(Plow,L),scale(lowcomb[i],-F.one));q=addpoly(q,scale(lowcomb[3],Fs[j]));targets.append(q)
print('FILTERED_NATIVE_SOURCE_TARGETS_READY','SOURCES',len(sources),'TERMS',[len(q)for q in targets],'SECONDS',time.monotonic()-begin_filter,flush=True)
mons=sorted({m for q in sources+targets for m in q},key=lambda m:(-sum(m),m));mi={m:j for j,m in enumerate(mons)};rows=[{mi[m]:c for m,c in q.items()}for q in sources];rem=[{mi[m]:c for m,c in q.items()}for q in targets];pool=list(range(len(rows)));history=[{}for q in sources];basis=[];dag=[];alphas=[{}for q in targets];pivotnorms=[]
# Reuse the exact unit-first sparse rowspace algorithm; its DAG records original-row witnesses.
alg=Path('work/2368_binary_Bfield_unit_pivots.py').read_text();a=alg.index('def complexity(');b=alg.index('identities=[]',a);part=alg[a:b].replace('begin_unit','begin_filter');exec(compile(part,'work/2368_filtered_algorithm','exec'))
answers=[]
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
 assert total==target,hidx;final=dict(ww[hidx])
 for j,c in ww[3].items():final[j]=final.get(j,F.zero)-Fs[[0,4,7][hidx]]*c
 for k,c in coeff.items():
  if not c:continue
  for j,a in sycoeff[k].items():final[j]=final.get(j,F.zero)+c*a
 actual={}
 for j,c in final.items():
  if c:actual=addpoly(actual,scale(normalized[j],c))
 assert actual==targetsA[hidx],('FULLORIGINALPfIDENTITY',hidx);print('FULL_ORIGINAL_FILTERED_P_A_LINEAR_PASS',hidx,'SOURCES',len(final),'SECONDS',time.monotonic()-begin_filter,flush=True);answers.append([[j,encode(c)]for j,c in final.items()if c])
report={'status':'PASS','scope':'ExactoriginalPfaffianP*threeAlinearidentitiesoverprovenBfield;DlinearsbyJ;ambientcoverneeds2varresidual','source_indices':orig_ix,'source_normalizations':sy['normalizing_constants'],'identities':answers,'syzygy_dependency_sha256':hashlib.sha256(Path('work/2369_Bzero_polynomial_syzygies.json.gz').read_bytes()).hexdigest(),'boundary_dependency_sha256':hashlib.sha256(Path('work/2363_Bzero_polynomial_D3_witness.json.gz').read_bytes()).hexdigest(),'filtered_pivots':len(basis),'elapsed_seconds':time.monotonic()-begin_filter};Path('work/2370_binary_filtered_A_witness.json.gz').write_bytes(gzip.compress(json.dumps(report,indent=2).encode(),9,mtime=0));print('PASS ALL_THREE_ORIGINAL_FILTERED_A_LINEAR_NECESSITIES',len(basis),flush=True)
