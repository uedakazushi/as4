from pathlib import Path
import sympy as s,json,time
start=time.monotonic();r=s.Symbol('r');t,z,ii=s.symbols('t z ii');K=s.QQ_I.frac_field(r)
lines=Path('work/2656_generic_point_FGLM.txt').read_text().split('LEX_GENERIC_POINT_DONE\n')[1].splitlines();e=s.sympify(lines[3].replace('^','**'),locals={'r':r,'q2':z,'q3':t,'ii':s.I});P=s.Poly(e,z);print('Q2_DEGREE',P.degree(),time.monotonic()-start,flush=True);H=s.Poly(s.expand(P.coeff_monomial(z)),t,domain=K).monic();print('MONIC_BASE_QUADRATIC',H.as_expr(),time.monotonic()-start,flush=True)
constant=s.Poly(P.coeff_monomial(1),t,domain=K);assert constant.rem(H).is_zero
L4=s.sympify(lines[4].replace('^','**'),locals={'r':r,'q2':z,'q3':t,'ii':s.I});lpoly=s.Poly(L4,z);cs=[]
for power in range(3):cs.append(s.Poly(lpoly.coeff_monomial(z**power),t,domain=K).rem(H))
print('FIBER_QUAD_PRENORMALIZED',[str(c.as_expr())for c in cs],time.monotonic()-start,flush=True)
inverse=s.invert(cs[2],H);norm=[c.mul(inverse).rem(H)for c in cs];assert norm[2].as_expr()==1
print('MONIC_FIBER_QUADRATIC', [str(c.as_expr())for c in norm],time.monotonic()-start,flush=True)
Path('work/2660_generic_point_quadratic_cover.json').write_text(json.dumps({'H':str(H.as_expr()),'fiber_coefficients':[str(c.as_expr())for c in norm],'seconds':time.monotonic()-start},indent=2)+'\n')
