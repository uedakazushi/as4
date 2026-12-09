from pathlib import Path
p=Path('work/3774_hcube4_split_f_filtration.py').read_text()
# Add the analysis transformation as a separate statement in the generator, not inside a quoted replacement.
marker="exec(compile(s,'h4_split_f_prepare','exec'))"
assert marker in p
# The generator first evaluates work3773 and then its transformed analysis. Insert the analysis modification into work3773 immediately before its exec of definitions.
base=Path('work/3773_hcube4_closed_filtration.py').read_text()
needle="exec(compile(s,'h4_point_filtration_functions','exec'))"
code='''from sympy.polys.rings import ring
 PR,bb,cc=ring('bb,cc',K);orig=[PR.from_dict({m:v.a for m,v in p.items()})for p in polys];assert all(not v.b for p in polys for v in p.values());gg=PR.zero
 for pp in orig:gg=pp if not gg else gg.gcd(pp)
 print('HCUBE4_POINT_COMMON_FACTOR',gg,flush=True)
 from sympy.polys.groebnertools import groebner
 GB=groebner(orig,PR,method='buchberger');print('HCUBE4_POINT_GB_COUNT',len(GB),flush=True)
 for pp in GB:
  print('HCUBE4_POINT_GB_TERMS',len(pp.to_dict()),'degree',max(sum(m)for m in pp.to_dict()),'support',sorted(pp.to_dict()),flush=True)
 uni=next(pp for pp in GB if all(m[0]==0 for m in pp.to_dict()));ff=uni.factor_list();print('HCUBE4_UNIVARIATE_FACTOR_DEGREES',[(max(sum(m)for m in pp.to_dict()),e)for pp,e in ff[1]],flush=True)
 Path('work/3778_hcube4_point_ideal.json').write_text(json.dumps({'gcd':str(gg),'gb':[str(pp)for pp in GB],'rho':str(rho),'chart':chart,'row_rank':len(piv)},indent=2)+'\\n')
 return'''
old="line=next(p for p in basis if all(sum(m)<=1 for m in p)and(p.get((1,0))or p.get((0,1))));swapped=False"
insert='s=s.replace('+repr(old)+','+repr(code)+')\n'
base=base.replace(needle,insert+needle)
Path('work/3778_hcube4_point_ideal_base.py').write_text(base)
p=p.replace("work/3773_hcube4_closed_filtration.py","work/3778_hcube4_point_ideal_base.py")
exec(compile(p,'h4_point_ideal_driver','exec'))
