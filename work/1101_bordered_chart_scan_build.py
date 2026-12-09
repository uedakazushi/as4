from pathlib import Path
text=Path('work/1076_simple_remaining_modular_scan.py').read_text();start=text.index("for name in('simple3_flag_full'");end=text.index(' for case in cases:',start)
text=text[:start]+'''for name in('simple3_flag_full','simple3_lambda2','simple3_lambda3'):
 D=build_model(False,name);R=D['ring'];v=D['variables']
 if name=='simple3_flag_full':cases=[{'name':'off2','substitutions':{0:1,2:1}},{'name':'off3','substitutions':{0:1,2:0,3:1}}]
 elif name=='simple3_lambda2':cases=[{'name':'v0one_v2one','substitutions':{0:1,2:1}},{'name':'v0zero_v11one','substitutions':{0:0,11:1}},{'name':'lowzero_v2zero_v5one','substitutions':{0:0,11:0,12:0,2:0,5:1}}]
 else:cases=[{'name':'v0one','substitutions':{0:1}}]
'''+text[end:];text=text.replace('1076_simple_remaining_modular_scan','1101_bordered_chart_scan').replace('timeout=55','timeout=55').replace('max_workers=3','max_workers=2').replace("D['generators']","D['bordered_generators']").replace('ring r=1009','ring r=0');text=text.replace("path.write_text(script);jobs.append", "(folder/(prefix+'_basis.txt')).unlink(missing_ok=True);path.write_text(script);jobs.append");Path('work/1101_bordered_chart_scan.py').write_text(text)
