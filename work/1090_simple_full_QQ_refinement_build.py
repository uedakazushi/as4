from pathlib import Path
text=Path('work/1086_simple_full_torus_scan.py').read_text();start=text.index(' off=[2,3');end=text.index(' for case in cases:',start)
text=text[:start]+''' cases=[{'name':'lowzero_v2one','substitutions':{0:0,1:0,6:0,2:1}},{'name':'off3','substitutions':{0:1,2:0,3:1}}]
'''+text[end:];text=text.replace('1086_simple_full_torus_scan','1090_simple_full_QQ_refinement').replace('ring r=1009','ring r=0');Path('work/1090_simple_full_QQ_refinement.py').write_text(text)
