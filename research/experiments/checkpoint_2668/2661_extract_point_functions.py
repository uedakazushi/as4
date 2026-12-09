from pathlib import Path
import sympy as s,json,time
start=time.monotonic();r,t,z=s.symbols('r t z');K=s.QQ_I.frac_field(r);data=json.loads(Path('work/2660_generic_point_quadratic_cover.json').read_text());H=s.Poly(s.sympify(data['H'],locals={'r':r,'t':t}),t,domain=K);fiber=[s.sympify(c,locals={'r':r,'t':t})for c in data['fiber_coefficients']]
lines=Path('work/2659_generic_point_full_FGLM.txt').read_text().split('LEX_GENERIC_POINT_DONE\n')[1].splitlines();out={}
for line,varname in zip(lines[5:9],['q1','p3','p2','p1']):
 var=s.Symbol(varname);e=s.sympify(line.replace('^','**'),locals={'r':r,'q2':z,'q3':t,'ii':s.I,varname:var});P=s.Poly(e,var);assert P.degree()==1;lead=P.coeff_monomial(var);assert lead.free_symbols<={r};raw=-P.coeff_monomial(1)/lead;Q=s.Poly(raw,z);assert Q.degree()<=1,(varname,Q.degree());cs=[s.Poly(Q.coeff_monomial(z**j),t,domain=K).rem(H).as_expr()for j in [0,1]];out[varname]=list(map(str,cs));print('EXACT_POINT_COORDINATE',varname,out[varname],time.monotonic()-start,flush=True)
plus=-(r**3+8)/(4*r*r)+s.I*(r**3-8)/(4*r*r);cc=[s.cancel(f.subs(t,plus))for f in fiber];print('PLUS_FIBER_COEFFICIENTS',list(map(s.factor,cc)),flush=True);disc=s.factor(cc[1]**2-4*cc[0]);print('PLUS_FIBER_DISCRIMINANT',disc,flush=True)
out.update({'H':str(H.as_expr()),'fiber_coefficients':list(map(str,fiber)),'t_plus':str(plus),'plus_fiber_coefficients':list(map(str,cc)),'plus_fiber_discriminant':str(disc),'seconds':time.monotonic()-start});Path('work/2661_generic_point_functions.json').write_text(json.dumps(out,indent=2)+'\n')
