from pathlib import Path
src=Path('work/cy0_245_twostar_big_final.py').read_text();src=src[:src.index("sat=s.symbols('sat')")]+"\npickle.dump((DD,small,rest,tr,polys,None),open('work/cy0_245_twostar_big_final_pre.pkl','wb'))\n";exec(compile(src,'big_pre','exec'))
