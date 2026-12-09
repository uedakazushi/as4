from pathlib import Path
s=Path('work/3774_hcube4_split_f_filtration.py').read_text()
needle="s=s.replace('CM=[[NativeQuadraticFraction(F,c.a,-c.b)for c in row]for row in C]','CM=Cminus')"
extra="""
s=s.replace("line=next(p for p in basis if all(sum(m)<=1 for m in p)and(p.get((1,0))or p.get((0,1))));swapped=False", "from sympy.polys.rings import ring\\n PR,bb,cc=ring('bb,cc',K);orig=[PR.from_dict({m:v.a for m,v in p.items()})for p in polys];assert all(not v.b for p in polys for v in p.values());gg=PR.zero\\n for p in orig:gg=p if not gg else gg.gcd(p)\\n print('HCUBE4_POINT_COMMON_FACTOR',gg,flush=True)\\n fac=gg.factor_list();print('HCUBE4_POINT_FACTOR_DEGREES',[(p.total_degree(),e)for p,e in fac[1]],flush=True)\\n Path('work/3776_hcube4_point_curve.json').write_text(json.dumps({'common_factor':str(gg),'polynomial_count':len(polys),'row_rank':len(piv)},indent=2)+'\\\\n')\\n return")
"""
assert needle in s;s=s.replace(needle,needle+extra);exec(compile(s,'h4_point_factor','exec'))
