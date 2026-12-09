from pathlib import Path
text=Path('work/1101_bordered_chart_scan.py').read_text();start=text.index("for name in('simple3_flag_full'");end=text.index(' for case in cases:',start)
text=text[:start]+'''for name in('simple3_lambda2',):
 D=build_model(False,name);R=D['ring'];v=D['variables'];ss=D['symbols'];off=[1,6,14,9,10]
 zero={0:0,11:0,12:0,2:0}
 cases=[{'name':'low_v5one_off'+str(j),'substitutions':zero|{5:1,**{k:0 for k in off[:i]},j:1}}for i,j in enumerate(off)]
 cases +=[{'name':'low_v5one_single','substitutions':zero|{5:1,**{k:0 for k in off}}},{'name':'low_doublezero','substitutions':zero|{5:0,3:-ss[7]/2}},{'name':'v0one_v2zero','substitutions':{0:1,2:0}},{'name':'lowzero_v2one','substitutions':{0:0,11:0,12:0,2:1}}]
'''+text[end:];text=text.replace('1101_bordered_chart_scan','1105_lambda2_low_torus_scan').replace('max_workers=2','max_workers=3');Path('work/1105_lambda2_low_torus_scan.py').write_text(text)
