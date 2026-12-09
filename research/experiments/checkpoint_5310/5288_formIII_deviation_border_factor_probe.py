exec(open('work/5282_export_formIII_deviation_M5.py').read().split('source_keys=[]')[0])
vv=s.symbols('v0:12');PP=[]
for ix,p in nn['sources']:
 if ix[:6]!=tuple(range(6)):continue
 dd={}
 for m,c in p.to_dict().items():dd[m[:12]]=dd.get(m[:12],s.Rational(0))+s.Rational(str(c))*2**m[-1]
 q=s.Poly.from_dict(dd,vv,domain=s.QQ).as_expr();polf=s.factor(q);rec={'indices':ix,'terms_lambda_two':len(dd),'factor_at_lambda_two':str(polf)};PP.append(rec);print(rec,flush=True)
Path('work/5288_formIII_border_factors_lambda_two.json').write_text(json.dumps(PP,indent=2)+'\n');print('FACTORIZATION_DISCOVERY_ONLY',time.monotonic()-st,flush=True)
