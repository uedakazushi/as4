from pathlib import Path
s=Path('work/5200_Sunit_AD_linearized_all_even_module.py').read_text()
s=s.replace("data=json.load(open('work/5198_Sunit_after_AD_relations.json'));H,C,f,j,p,x,y=S.symbols('H C f j p x y');", "data=json.load(open('work/5193_Sunit_original_setup.json'));A,H,C,D,f,j,p,w,x,y=S.symbols('A H C D f j p w x y');sub={D:-H*C,w:A*H+A*y/2-H*C*y-3};data={'Q':[str(S.expand(S.sympify(q.replace('^','**')).subs(sub,simultaneous=True)))for q in data['sources'][:15]],'P':str(S.expand(S.sympify(data['P'].replace('^','**')).subs(sub,simultaneous=True)))};")
s=s.replace('(H**3-y*H*H+x*H-1)*PP','(A-2*H*y+4*H*H-2*H*C)*PP').replace("(('H','C','x','y'))","(('A','H','C','x','y'))").replace('ring rr=0,(H,C,x,y),dp;','ring rr=0,(A,H,C,x,y),dp;').replace('5200_','5203_').replace('AD_LINEARIZED','DONLY_LINEARIZED')
Path('work/5203_Sunit_Donly_linearized_even_module.py').write_text(s)
