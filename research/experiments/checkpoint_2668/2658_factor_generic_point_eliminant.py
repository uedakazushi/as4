import sympy as s,json,time
from pathlib import Path
start=time.monotonic();r,t,ii=s.symbols('r t ii');text=Path('work/2656_generic_point_FGLM.txt').read_text().split('LEX_GENERIC_POINT_DONE\n')[1].splitlines();f=s.sympify(text[2].replace('^','**'),locals={'r':r,'q3':t,'ii':s.I});print('ELIMINANT_PARSED',s.Poly(f,t).degree(),time.monotonic()-start,flush=True)
coeff,fac=s.factor_list(f,r,t,extension=s.I);print('FACTORED_GENERIC_POINT_ELIMINANT',[(str(g),e)for g,e in fac],time.monotonic()-start,flush=True);Path('work/2658_generic_point_eliminant_factors.json').write_text(json.dumps({'coefficient':str(coeff),'factors':[[str(g),int(e)]for g,e in fac],'seconds':time.monotonic()-start},indent=2)+'\n')
