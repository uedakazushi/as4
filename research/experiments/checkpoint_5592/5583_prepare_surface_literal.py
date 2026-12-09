from pathlib import Path
import json
j=lambda n:json.load(open('work/'+n+'.json'))
a=j('5528_generic_K_deformation_finite_Koszul');b=j('5532_K_deformation_alternate_minors');r=j('5571_K_surface_resultant_inventory');f=j('5574_K_surface_exact_fibers');o=j('5576_K_surface_fiber_orbits');loc=j('5577_K_surface_closed_local_units');assert len(loc['cases'])==23
literal={'generic_D1':a['finite_filtration'],'D1_factors':a['D_factors'],'generic_D2':b['finite_filtration'],'D2_norms':b['norms'],'D2_factors':j('5570_K_surface_second_localization')['D2_factors'],'factor_cover':j('5570_K_surface_second_localization'),'resultant_inventory':{k:r[k]for k in ['expected_pairs','completed_pairs','records','q_pool']},'saturated_fibers':f['fibers'],'fiber_orbits':o,'local_units':loc}
Path('work/5583_surface_literal.json').write_text(json.dumps(literal,indent=2)+'\n')
