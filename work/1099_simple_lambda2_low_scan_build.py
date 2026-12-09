from pathlib import Path
text=Path('work/1094_simple_lambda2_refinement.py').read_text();start=text.index(' cases=[');end=text.index(' for case in cases:',start)
text=text[:start]+''' cases=[{'name':'v0v11zero_v12one','substitutions':{0:0,11:0,12:1}},{'name':'lowzero_v2one','substitutions':{0:0,11:0,12:0,2:1}},{'name':'lowzero_v2zero_v5one','substitutions':{0:0,11:0,12:0,2:0,5:1}}]
'''+text[end:];text=text.replace('1094_simple_lambda2_refinement','1099_simple_lambda2_low_scan');Path('work/1099_simple_lambda2_low_scan.py').write_text(text)
