from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();verifier=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.py');s=verifier.read_text();cut=s.index("    expected=inp['positive_minors']");s=s[:cut]+"    return {'point':point,'prime':p,'full_rank':rank,'full_minor_rows':rows,'full_minor_columns':cols,'full_minor_determinant':det,'boundary_rank':rk,'boundary_minor_columns':bc,'boundary_minor_determinant':bdet}\n";env={'__name__':'diagonal_probe','__file__':str(verifier.resolve())};exec(compile(s,str(verifier),'exec'),env);env['inp']=dict(env['inp']);env['inp']['point']=[2,2,0];out=env['verify_bounds_and_seed']();out['status']='EXACT_GF_NONZERO_MINORS_PROVE_GENERIC_DIAGONAL_QQ_LOWER_RANKS_NOT_FULL_CLASSIFICATION';ctx=fmpq_mpoly_ctx.get(('n',));n=ctx.gen(0);pc=fmpq_mpoly_ctx.get(('x','y'));parent=env['inp'];lit=json.loads(gzip.decompress((Path.cwd()/parent['literal_data']).read_bytes()));den=[]
for rec in lit['records']:
 p=fmpq_mpoly(rec['common_denominator'],pc);dd={}
 for m,c in p.to_dict().items():dd[sum(m)]=dd.get(sum(m),fmpq(0))+c
 poly=fmpq_poly([dd.get(j,fmpq(0))for j in range(max(dd)+1)]);assert poly;den.append({'target_key':rec['target_key'],'restricted_denominator_degree':poly.degree(),'coefficients':[str(c)for c in poly.coeffs()]})
out['old_exact_plane_literal_denominators_nonzero_on_diagonal']=den;out['seconds']=time.monotonic()-st;Path('work/4463_diagonal_generic_rank_probe.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['full_rank'],out['boundary_rank'],[(r['target_key'],r['restricted_denominator_degree'])for r in den],out['seconds'],flush=True)
