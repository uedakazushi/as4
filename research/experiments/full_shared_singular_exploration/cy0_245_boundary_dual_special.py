from pathlib import Path
src=Path('work/cy0_242_dual_special.py').read_text();start=src.index("exec(src,globals());R,vv=");src=src[:start]+'''exec(src,globals())
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
lam,x,g,U,Km,A,B,C,J,D,R=setup();vv=normal(lam,1,x,g,1);R=R.subs(vv,simultaneous=True).subs(lam,(-1+s.I)/2).applyfunc(s.cancel);K=s.QQ_I.frac_field(s.symbols('unused'));out=custom_filtration(R,K,[],{});print('DIMS',out['dimensions'],flush=True)
pickle.dump(out,open('work/cy0_245_boundary_dual_special.pkl','wb'))
''';exec(compile(src,'boundary_dual','exec'))
