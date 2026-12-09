import json,sympy as s
from pathlib import Path
v=s.symbols('v:15');x=s.symbols('x:12');r,t,A,C,b,p,c,h,k=s.symbols('r s A C b p c h k');lv=dict(zip(map(str,v),v));lx=dict(zip(map(str,x),x));old=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());rec=json.loads(Path('work/1245_lambda3_projected_kernel_CRT_certificate.json').read_text());su={v[0]:1,v[1]:r,v[6]:t,v[2]:b,v[3]:p,v[4]:2*c+A,v[5]:c,v[7]:-b,v[8]:2*h+C,v[9]:k,v[10]:h,v[13]:-(A-C)/4-(r-t)*b/2};images={xx:s.expand(s.sympify(q,locals=lv).subs(su,simultaneous=True))for xx,q in zip(x,old['new_coordinates'])};forms=[s.factor(s.sympify(q,locals=lx).subs(images,simultaneous=True))for q in rec['primitive_linear_forms']]
for j,q in enumerate(forms):print('OLD_PL_MOD_NEW_L',j,q,flush=True)
Path('work/1372_lambda3_old_PL_mod_new_linear_report.json').write_text(json.dumps({'scope':'ExactoldQQnecessaryPLafterD0,newL,v0one','forms':list(map(str,forms))},indent=2)+'\n')
