from pathlib import Path
text=Path('work/1076_simple_remaining_modular_scan.py').read_text();start=text.index("for name in('simple3_flag_full'");end=text.index(' for case in cases:',start)
text=text[:start]+'''for name in('simple3_lambda2',):
 D=build_model(False,name);R=D['ring'];v=D['variables']
 cases=[{'name':'v0one_v2one','substitutions':{0:1,2:1}},{'name':'v0one_v2zero','substitutions':{0:1,2:0}},{'name':'v0zero_v11one','substitutions':{0:0,11:1}}]
'''+text[end:];text=text.replace('1076_simple_remaining_modular_scan','1094_simple_lambda2_refinement').replace('timeout=55','timeout=45');text=text.replace("path.write_text(script);jobs.append", "(folder/(prefix+'_basis.txt')).unlink(missing_ok=True);path.write_text(script);jobs.append");Path('work/1094_simple_lambda2_refinement.py').write_text(text)
