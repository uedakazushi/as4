from pathlib import Path
import json,runpy,time,sympy as S
st=time.monotonic();p=Path('work/4705_diagonal_local_unit_minor_cover.py');src=p.read_text().split('for rec in records:')[0];ns={'__name__':'local_cover_audit','__file__':str(p.resolve())};exec(compile(src,str(p),'exec'),ns);encode=ns['encode'];ev=ns['ev'];depth=ns['depth'];construct=ns['construct'];records=json.load(open('work/4704_generic_diagonal_basis_trace_filtration.json'));locals=json.load(open('work/4705_diagonal_local_unit_minor_cover.json'));n,h=S.symbols('n h');down=S.Poly((n*n-1)*(n-3),n);reports=[]
for rec in records:
 branch=rec['branch'];model=construct(Path.cwd(),branch);expected=rec['filtration']['basis_trace'];covers=[r for r in locals if r['branch']==branch];assert len(expected)==154 and len(covers)==(10 if branch=='h1' else 11);V=list(map(encode,model['V']));unitvalues=list(map(encode,[ns['full_norm'](model[k]) for k in ['P','f','normalization_scale']]))
 for r in covers:
  assert r['finite_filtration']['basis_trace']==expected and len(r['full_norm_unit_minor_values'])==197 and all(r['full_norm_unit_minor_values']);prime=r['prime'];at=r['parameter_root'];roots=r['all_split_embedding_roots'];assert len(roots)==16
  for v in V:
   for e in roots:ev(v,at,e[:depth(v)+1],prime)
  for v in unitvalues:assert all(ev(v,at,[e[0]],prime) for e in roots)
  assert branch=='h1' or at%prime
 covered={tuple(r['irreducible_parameter_factor']) for r in covers};remaining=[g for g in rec['localization_factors'] if tuple(g) not in covered];assert len(covered)+len(remaining)==len(rec['localization_factors']);pushed=[]
 for g in remaining:
  expr=sum(S.Rational(c)*(n if branch=='h1' else h)**j for j,c in enumerate(g));norm=expr if branch=='h1' else S.resultant(h*h+(1-n)*h+1,expr,h);norm=S.Poly(norm,n);assert not norm.is_zero;down*=norm;pushed.append({'factor':g,'resultant_down_to_n':str(norm.as_expr())})
 reports.append({'branch':branch,'generic_basis_rank_trace':expected,'covered_factors':len(covers),'all_local_original_V_coordinates_regular_at_recorded_root':True,'P_f_and_normalization_scale_norms_units_in_all_branches':True,'all_local197_unit_norms_and154_ranks_match_generic':True,'remaining_factors':remaining,'downward_resultants':pushed})
co,fs=down.factor_list();D=S.Poly(1,n)
for f,e in fs:D*=f.monic()
expected=S.Poly((n*n-1)*(n-3)*(3*n-5)*(n-5)*(n-7)*(2*n+3)*(n*n-2*n-7)*(2*n*n-n+1),n).monic();assert D==expected
report={'status':'PASS_GENERIC_DIAGONAL_LOCAL_MINOR_COVER_AND_EXPLICIT_DEGREE11_EXCEPTION_SUPPORT','branches':reports,'remaining_exception_polynomial':str(expected.as_expr()),'factorization':[str(f.monic().as_expr()) for f,e in fs],'degree':int(expected.degree()),'local_irreducible_factors_covered':21,'local_finite_filtrations_per_cover':11,'local_norm_units_per_cover':197,'generic_basis_calls_per_branch':154,'scope':'Local Cramer extension data and exception support; full allclosed AS theorem still requires the finitefree candidate immersion argument and all excluded closed coefficients.','seconds':time.monotonic()-st};Path('work/4710_diagonal_local_cover_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['factorization'],report['seconds'],flush=True)
