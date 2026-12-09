import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};base=s.Matrix([[s.sympify(e,locals=ns)for e in row]for row in D['C']])
for jj in[1,2,3]:
 for sign in[1,-1]:
  ii=sign*s.I;sub={zz:0 for zz in z};sub[z[0]]=sub[z[jj]]=1
  if jj==2:
   sub.update({z[8]:z[8],z[10]:z[10],z[14]:z[14],z[11]:-2*ii*z[14],z[4]:((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2,z[5]:((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4})
  else:sub.update({z[10]:z[10],z[14]:z[14],z[11]:-2*ii*z[14],z[8]:-2*ii*z[10],z[5]:ii*z[10]-ii*z[14],z[4]:-2*z[10]-2*z[14]})
  C=base.subs(sub,simultaneous=True);Th=(s.I*C[6:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);pure=[]
  for j in range(6):
   if all(Th[k,j]==0 for k in range(6)if k!=j)and Th[j,j]in[s.Rational(1,2),-s.Rational(1,2)]:pure.append((j,str(Th[j,j])))
  print('TYPE',jj,sign,'PURE',pure,flush=True)
  print('THETA',[[str(e)for e in row]for row in Th.tolist()],flush=True)
