from pathlib import Path
p=Path('work/3031_height_aware_D0_univariate_module.py').read_text();p=p.replace('localization_factors=(g[-2]-2,g[-2],g[-1])','localization_factors=(g[-2]-2,g[-2]+2,g[-1])').replace("value.loc[1:]==(0,0)","value.loc[2]==0").replace("row.loc[1:]==(0,0)","row.loc[2]==0").replace("'base_units':['xi','xi-2']","'base_units':['xi','xi-2','xi+2'],'omitted_xi_plusminus2_already_excluded_by':'proved three-fiber theorem617'").replace('3031','3033')
Path('work/3033_D0_height_aware_both_exception_units.py').write_text(p)
