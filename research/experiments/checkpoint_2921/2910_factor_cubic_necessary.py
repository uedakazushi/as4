from pathlib import Path
import sympy as s,json,time
st=time.monotonic();d=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());V=s.symbols('v0:12');xi,eta=s.symbols('xi eta');loc=dict(zip(map(str,V),V));loc.update(xi=xi,eta=eta);out=[]
for i,r in enumerate(d['nonzero_chart_equations']):
 p=s.sympify(r['divided_equation'],locals=loc).subs(V[11],1);co,ff=s.factor_list(p);rec={'index':i,'content':str(co),'factors':[[str(a),int(e)]for a,e in ff]};out.append(rec);print('CUBIC_FACTOR',i,[(s.Poly(a,*V[:11]).total_degree(),len(s.Poly(a,*V[:11]).terms()),e)for a,e in ff],time.monotonic()-st,flush=True)
Path('work/2910_factor_cubic_necessary.json').write_text(json.dumps({'status':'EXACT_QQ_FACTORIZATIONS_ONLY','factors':out},indent=2)+'\n')
