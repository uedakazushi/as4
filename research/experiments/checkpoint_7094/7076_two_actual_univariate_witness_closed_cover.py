"""Exact two-frame Bezout cover over declared QQ[s] localization, any 3 targets."""
from pathlib import Path
import gzip,json,time,hashlib,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
assert len(sys.argv)==4
start=time.monotonic();first,second,outprefix=sys.argv[1:];pc=fmpq_mpoly_ctx.get(('k',));s=pc.gen(0);units=[s,s-2,s-4,3*s-16,2*s-3,4*s+3];records=[]
def dense(p):
 d=p.to_dict();return fmpq_poly([d.get((i,),0)for i in range(p.total_degree()+1)])
def textpoly(p):return str(pc.from_dict({(i,):p[i]for i in range(p.degree()+1)if p[i]}))
def archive(path,data):
 with gzip.GzipFile(path,'wb',mtime=0)as f:f.write((json.dumps(data,indent=2)+'\n').encode())
for prefix in[first,second]:assert json.load(open(prefix+'.json'))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
for t in range(3):
 witness=[];Ds=[];Ns=[];tk=None
 for j,prefix in enumerate([first,second]):
  path=Path(prefix+f'.target{t}.literal.json.gz');r=json.load(gzip.open(path,'rt'));D=fmpq_mpoly(r['common_denominator'],pc);N=[fmpq_mpoly(x,pc)for x in r['cleared_residual_source_numerators']];g=D
  for n in N:
   if n:g=g.gcd(n)
  oldD=D;oldN=N;D=D//g;N=[n//g for n in N];assert D*g==oldD and all(n*g==p for n,p in zip(N,oldN));Ds.append(D);Ns.append(N)
  if tk is None:tk=r['target_key']
  assert tk==r['target_key']
  wp=outprefix+f'.target{t}.frame{j}.normalized.json.gz';archive(wp,{'target_key':tk,'common_denominator':str(D),'cleared_residual_source_numerators':list(map(str,N)),'removed_common_factor':str(g),'source_literal_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'source_positive_allrows_report_sha256':hashlib.sha256(Path(prefix+'.json').read_bytes()).hexdigest(),'status':'EXACT_COMMON_FACTOR_DIVISION_OF_PASSED_ALLROW_INTEGER_IDENTITY'});witness.append(wp)
 d=Ds[0].gcd(Ds[1]);unknown=d;ex=[]
 for f in units:
  e=0
  while unknown and not unknown%f:unknown//=f;e+=1
  ex.append(e)
 unknown/=unknown.leading_coefficient();a,b=map(dense,Ds);dg,u,v=a.xgcd(b);assert u*a+v*b==dg and textpoly(dg)==str(d)
 bp=outprefix+f'.target{t}.bezout_dag.json.gz';archive(bp,{'target_key':tk,'old_denominator':str(Ds[0]),'new_denominator':str(Ds[1]),'gcd_monic':str(d),'u':textpoly(u),'v':textpoly(v),'identity':'u*D0+v*D1=gcd_monic','normalized_actual_witnesses':witness,'proof':'Multiply first allrow identity byu andsecond byv andadd. Then gcd*T is a combination of ACTUAL sources. Only dividegcd aftersixfactorcheck.'})
 rec={'target_key':tk,'first_denominator_degree':int(Ds[0].total_degree()),'second_denominator_degree':int(Ds[1].total_degree()),'closed_cover_gcd_monic':str(d),'known_six_factor_powers':ex,'unknown_gcd_degree':int(unknown.total_degree()),'unknown_gcd_monic':str(unknown),'all_Bezout_coefficients_exact_QQ_polynomials':True,'Bezout_polynomial_identity_checked':True,'normalized_witnesses':witness,'bezout_dag':bp};records.append(rec);print('TWO_ACTUAL_FRAME_EXACT_CLOSED_COVER',tk,'Ddegrees',rec['first_denominator_degree'],rec['second_denominator_degree'],'gcd',str(d),'seconds',time.monotonic()-start,flush=True)
q={'status':'PASS_ALL_CLOSED_RESIDUAL_TARGET_MEMBERSHIP_OVER_DECLARED_SIX_FACTOR_RING'if all(x['unknown_gcd_degree']==0 for x in records)else'EXACT_COVER_HAS_UNCOVERED_UNKNOWN_CLOSED_ROOTS','records':records,'original_kappa':3,'serialized_k_is_original_tau':True,'only_six_declared_factors_and_QQ_constants_inverted':True,'uses_finite_samples_as_membership_or_upper_rank_proof':False,'scope':'Exact residual membership; actual frame/source binding, target units and original relation/source provenance required separately. Conditional B source assumes original L; original PL source does not. No AS exclusion by this report alone.','seconds':time.monotonic()-start};Path(outprefix+'.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'],flush=True)
