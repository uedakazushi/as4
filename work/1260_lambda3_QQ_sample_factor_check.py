from pathlib import Path
import sympy as s,json
h=s.Symbol('h');v=s.symbols('v:15');loc={str(x):x for x in v};loc['h']=h;lex=s.sympify('['+Path('work/1228_lambda3_QQ_low23_lex_basis.txt').read_text().replace('^','**')+']',locals=loc);f=s.Poly(lex[0],h,domain=s.QQ);odd=(2,3,4,5,7,8,9,10,13);values={v[0]:s.Integer(1),v[1]:s.Integer(2),v[6]:s.Integer(3)}
for j in odd:
 p=next(p for p in lex[1:]if p.has(v[j]));co=s.diff(p,v[j]);assert not co.free_symbols;values[v[j]]=s.Poly(-(p-co*v[j])/co,h,domain=s.QQ)
A=values[v[4]]-2*values[v[5]];C=values[v[8]]-2*values[v[10]];D=values[v[2]]+values[v[7]];products=[s.rem(A*C,f),s.rem(C*D,f),s.rem(D*A,f)];print('QQ_LOW23_PRODUCT_REMAINDERS_ZERO',[p.is_zero for p in products],flush=True);components=[]
for ff,e in s.factor_list(f)[1]:
 active=[not s.rem(p,ff).is_zero for p in(A,C,D)];print('QUARTIC_AXIS_FLAGS',ff.as_expr(),active,flush=True);components.append({'factor':str(ff.as_expr()),'axis_A_C_D_nonzero':active})
Path('work/1260_lambda3_QQ_sample_factor_check_report.json').write_text(json.dumps({'pair_product_remainders_zero':[p.is_zero for p in products],'component_axes':components},indent=2)+'\n')
