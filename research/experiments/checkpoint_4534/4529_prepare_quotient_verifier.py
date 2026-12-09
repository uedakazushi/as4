from pathlib import Path
s=Path('work/4526_commutative_polynomial_vectors.py').read_text()
# Keep the exact polynomial-vector arithmetic, replacing the discovery elimination by independent certificate checks.
s=s.replace('import json,itertools,time,struct,io,math,subprocess,functools,gzip','import json,itertools,time,struct,io,math,subprocess,functools,gzip\nfrom flint import nmod_mat')
a=s.index('start=time.monotonic();');b=s.index('def ed(',a);s=s[:a]+'z=fmpq_poly([]);o=fmpq_poly([1]);q=fmpq_poly([0,1])\n'+s[b:]
a=s.index('src=fmpq_mpoly_ctx.get');b=s.index('def groups(',a);s=s[:a]+s[b:]
a=s.index('Q=[groups(');b=s.index('@functools.cache',a)
setup='''def verify_quotients(source_data,coordinate_paths,selected,minor_metadata):
 start=time.monotonic();src=source_data['context'];D={'Q':list(map(str,source_data['Q'])),'P':str(source_data['P']),'Pf':list(map(str,source_data['Pf']))}
 Q=[groups(p)for p in source_data['Q']];allF=[groups(p)for p in source_data['Pf']];F=[allF[j]for j in selected];mult={1:[Vec([o if j==i else z for j in range(9)])for i in range(9)]};dims=[1,9];basis={0:[(0,)*9],1:[tuple(int(i==j)for i in range(9))for j in range(9)]};records=[];positive_minors=[]
'''
body=s[b:];a=body.index('def export(');b=body.index('for degree in range(2,8):',a);body=body[:a]+body[b:]
a=body.index(" path=OUT/('d'");b=body.index(' for row in rows:',a)
replace=''' rec=json.loads(gzip.decompress(Path(coordinate_paths[degree-2]).read_bytes()));assert rec['degree']==degree and rec['ncols']==ncols;free=rec['free_columns'];width=len(free)
 def dec(cs):return fmpq_poly(list(map(fmpq,cs)))
 assert len(rec['coordinates'])==ncols
 co={j:Vec([dec(rec['coordinates'][j]['n'].get(str(k),[]))for k in range(width)],dec(rec['coordinates'][j]['d']))for j in range(ncols)}
 for k,j in enumerate(free):assert co[j].d==o and co[j].n==[o if a==k else z for a in range(width)]
 meta=minor_metadata[degree-2];assert len(meta['rows'])==len(meta['columns'])==ncols-width and len(set(meta['rows']))==len(meta['rows'])and len(set(meta['columns']))==len(meta['columns'])
 prime=meta.get('prime',1000000007);samples=[meta['sample']]if 'sample'in meta else[2,3,5,7,11,13];det=0
 for sample in samples:
  def ev(p):
   value=0
   for c in reversed(p.coeffs()):
    num,den=int(c.numerator)%prime,int(c.denominator)%prime;assert den;value=(value*sample+num*(1 if den==1 else pow(den,-1,prime)))%prime
   return value
  M=nmod_mat([[ev(rows[i][j])if j in rows[i]else 0 for j in meta['columns']]for i in meta['rows']],prime);det=int(M.det())
  if det:break
 assert det,'NO_POSITIVE_CONSTANT_RANK_MINOR'
 if 'determinant'in meta:assert det==meta['determinant']
 positive_minors.append(dict(meta,prime=prime,sample=sample,determinant=det));print('PASS_NONZERO_CONSTANT_MINOR_GIVES_QQ_Q_LOWER_RANK',degree,len(meta['rows']),det,time.monotonic()-start,flush=True)
'''
body=body[:a]+replace+body[b:]
body=body.replace("len(pivots)","ncols-width")
a=body.index(' def enc(p):');b=body.index('for j,pf in enumerate(allF):',a)
body=body[:a]+''' records.append({'degree':degree,'dimension':width,'rank':ncols-width,'source_rows':len(rows),'seconds':time.monotonic()-start});print('PASS_INDEPENDENT_COMPLETE_COMMUTATIVE_QUOTIENT',degree,width,time.monotonic()-start,flush=True)
'''+body[b:]
a=body.index("report={'status'");body=body[:a]+'''return {'status':'PASS_INDEPENDENT_GENERIC_DISCRIMINANT_P_SQUARED_SIX_LINEAR_NECESSITIES','dimensions':dims,'degrees':records,'positive_constant_minors':positive_minors,'P_linear_results':results,'seconds':time.monotonic()-start}
'''
body=body.replace("results.append({'P_power':power,'linear_index':j,'zero_in_original_graded_quotient':v.iszero()});print", "assert v.iszero()==(power==2);results.append({'P_power':power,'linear_index':j,'zero_in_original_graded_quotient':v.iszero()});print")
s=s[:a] if False else s
# The module prefix ends immediately before Q setup; retain imports/arithmetic/groups only.
prefix=s[:s.index('Q=[groups(')]
text=prefix+setup+'\n'.join(' '+line if line else ''for line in body.splitlines())+'\n'
Path('code/univariate_commutative_quotient_certificate.py').write_text(text)
# Only discovery reads native pivot transcripts; the permanent verifier receives pinned minor indices.
metadata=[]
for degree in range(2,8):
 rows=[];cols=[]
 for p in sorted(Path('work/4526_commutative_vectors').glob('d'+str(degree)+'_run*_pivots.txt')):
  for row in p.read_text().splitlines()[1:]:
   a,b=map(int,row.split());rows.append(a);cols.append(b)
 metadata.append({'degree':degree,'rows':rows,'columns':cols})
import json
Path('work/4529_positive_minor_proposals.json').write_text(json.dumps(metadata,indent=2)+'\n')
print('INDEPENDENT_COORDINATE_AND_POSITIVE_MINOR_VERIFIER_PREPARED')
