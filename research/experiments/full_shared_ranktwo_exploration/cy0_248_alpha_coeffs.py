from pathlib import Path
src=Path('work/cy0_248_alpha_polynomial.py').read_text();src=src[:src.index('low={}')]+"\npickle.dump((D,z,NN,LL,nc,lc,qc),open('work/cy0_248_alpha_coeffs.pkl','wb'))\n";exec(compile(src,'alpha_coeffs','exec'))
