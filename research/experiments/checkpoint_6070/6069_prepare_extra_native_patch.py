from pathlib import Path
s=Path('work/6063_prove_four_quartic_memberships.py').read_text()
s=s.replace("pairs=[r['pair']for r in selection['selected']]","pairs=[json.load(open('work/6068_extra_quartic_patch_GF.json'))['extra_relation']['pair']]")
s=s.replace('6063_four_quartic_membership_state.json','6069_extra_quartic_membership_state.json').replace('while index<4:','while index<1:')
s=s.replace("selection['selected'][index]['quartic_coefficients']","next(r for r in selection['all_cases']if r['pair']==pairs[index])['quartic_coefficients']")
a=s.index(' pointmatrix=nmod_mat(');b=s.index('\nexcept Pause as e:',a)
s=s[:a]+''' wall=json.load(open('work/6068_extra_quartic_patch_GF.json'));kv,tv=wall['point'];prime=wall['prime'];old=json.load(open('work/6063_four_quartic_membership_state.json'))['completed_relations'];pointrows=[]
 for record in old+completed:
  row=[]
  for encoded in record['quartic_coefficients']:
   c=RF.decode(encoded);den=int(c.den(kv,tv))%prime;assert den;row.append(int(c.num(kv,tv))%prime*pow(den,-1,prime)%prime)
  pointrows.append(row)
 assert nmod_mat(pointrows[:4],prime).rank()==3 and nmod_mat(pointrows,prime).rank()==4
 wallpoly=ns['fmpz_mpoly'](wall['wall_polynomial'],PC);assert int(wallpoly(kv,tv))%prime==0
 report=save('PASS_NATIVE_EXTRA_QUARTIC_RELATION_ALL495_AND_POSITIVE_WALL_POINT_RANK4',{'wall_point':[kv,tv],'prime':prime,'five_rows_at_wall_point':pointrows,'old_four_rank_at_wall_point':3,'with_extra_rank_at_wall_point':4,'scope':'Exactfifthcoefficientidentityall495;positivepointonselecteddetfactorrestoresrank4. Notallclosedmembership/exclusiontheorem. Needsourceunit/localization/othercoefficientfactors.'});print(report['status'],'point',kv,tv,'seconds',report['seconds_this_run'],flush=True)
'''+s[b:]
Path('work/6069_native_extra_quartic_patch.py').write_text(s)
