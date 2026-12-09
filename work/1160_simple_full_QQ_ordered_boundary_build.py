from pathlib import Path
text=Path('work/1086_simple_full_torus_scan.py').read_text().replace("D['generators']","D['bordered_generators']").replace('ring r=1009','ring r=0').replace('1086_simple_full_torus_scan','1160_simple_full_QQ_ordered_boundary').replace('timeout=45','timeout=20')
text=text.replace("for i,j in enumerate(off)]","for i,j in enumerate(off)if i>=2]")
Path('work/1160_simple_full_QQ_ordered_boundary.py').write_text(text)
