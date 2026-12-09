from pathlib import Path
import gzip,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();p=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json');inp=json.loads(p.read_text());lit=json.loads(gzip.decompress(Path(inp['literal_data']).read_bytes()));ctx=fmpq_mpoly_ctx.get(('x','y'));x,y=ctx.gens();out=[]
for rec in lit['records']:
 D=fmpq_mpoly(rec['common_denominator'],ctx);unit,factors=D.factor();fac=[{'polynomial':str(q),'multiplicity':int(e),'degrees':list(map(int,q.degrees())),'terms':len(q)}for q,e in factors]
 rebuilt=ctx.constant(unit)
 for q,e in factors:rebuilt*=q**e
 assert rebuilt==D
 out.append({'target_key':rec['target_key'],'unit':str(unit),'factors':fac});print('T_ZERO_LITERAL_DENOMINATOR_FACTORIZATION',rec['target_key'],fac,time.monotonic()-st,flush=True)
Ds=[fmpq_mpoly(rec['common_denominator'],ctx)for rec in lit['records']];swapped=[d.compose(y,x)for d in Ds];g=Ds[0]
for d in Ds[1:]+swapped:g=g.gcd(d)
print('COMMON_GCD_ALL_TARGETS_AND_REFLECTION',str(g),flush=True)
Path('work/4187_tzero_necessity_denominator_locus.json').write_text(json.dumps({'status':'PASS_EXACT_DENOMINATOR_FACTORIZATION_ONLY','records':out,'common_gcd_all_targets_and_reflection':str(g),'scope':'Each identity is valid on the open set where its own denominator is nonzero. The gcd alone does not certify the union of three-target opens. No necessity statement on all closed points.','seconds':time.monotonic()-st},indent=2)+'\n')
