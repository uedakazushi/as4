from pathlib import Path
text=Path('work/1101_bordered_chart_scan.py').read_text();start=text.index("for name in('simple3_flag_full'");end=text.index(' for case in cases:',start)
text=text[:start]+'''import sympy as s
for name in('simple3_flag_full',):
 D=build_model(False,name);R=D['ring'];v=D['variables']
 cases=[{'name':'off2_sat_linear','substitutions':{0:1,2:1},'invert':'v1-v6-1'},{'name':'off2_sat_v7','substitutions':{0:1,2:1},'invert':'v7^2-1'},
 {'name':'off2_v7plus','substitutions':{0:1,2:1,7:1}},{'name':'off2_v7minus','substitutions':{0:1,2:1,7:-1}},
 {'name':'off2_branch1','substitutions':{0:1,2:1,7:1,10:s.Rational(1,2)}},{'name':'off2_branch2','substitutions':{0:1,2:1,7:-1,10:-s.Rational(1,2)}},{'name':'off2_branch3','substitutions':{0:1,2:1,7:-1,10:s.Rational(3,2)}},
 {'name':'off3_sat_v6','substitutions':{0:1,2:0,3:1},'invert':'v6+1'},{'name':'off3_v6minus','substitutions':{0:1,2:0,3:1,6:-1}}]
'''+text[end:]
text=text.replace('1101_bordered_chart_scan','1146_simple_full_rabinowitsch_scan').replace('timeout=55','timeout=30').replace('max_workers=2','max_workers=3')
text=text.replace("+['h'];prefix=", "+['h']+(['q']if'invert'in case else[]);prefix=")
needle="+')-1;\\nideal G=slimgb(J);"
replacement="+')-1'+(',q*('+case['invert']+')-1'if'invert'in case else'')+';\\nideal G=slimgb(J);"
assert needle in text
text=text.replace(needle,replacement)
Path('work/1146_simple_full_rabinowitsch_scan.py').write_text(text)
