from pathlib import Path
text=Path('work/1076_simple_remaining_modular_scan.py').read_text();start=text.index("for name in('simple3_flag_full'");end=text.index(' for case in cases:',start)
text=text[:start]+'''for name in('simple3_flag_full',):
 D=build_model(False,name);R=D['ring'];v=D['variables']
 off=[2,3,5,7,8,10,4,9,11,13,12,14]
 cases=[{'name':'off'+str(j),'substitutions':{0:1,**{k:0 for k in off[:i]},j:1}}for i,j in enumerate(off)]
'''+text[end:]
text=text.replace('1076_simple_remaining_modular_scan','1086_simple_full_torus_scan').replace('timeout=55','timeout=45');text=text.replace("path.write_text(script);jobs.append", "(folder/(prefix+'_basis.txt')).unlink(missing_ok=True);path.write_text(script);jobs.append");Path('work/1086_simple_full_torus_scan.py').write_text(text)
