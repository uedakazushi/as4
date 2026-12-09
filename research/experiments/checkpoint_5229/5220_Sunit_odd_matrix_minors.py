from pathlib import Path
import json,sympy as S,itertools,time,functools
st=time.monotonic();data=json.load(open('work/5193_Sunit_original_setup.json'));A,H,C,D,f,j,p,w,x,y=S.symbols('A H C D f j p w x y');LF,MP=S.symbols('LF MP');sub={A:2*H*(y-2*H-C),D:-H*C,w:H*y*y-4*H**3-2*H*(H+y)*C-3,x:1/H+y*H-H*H,j:(f+LF)/H**2,p:(2*f+MP)/H};rows=[];indices=[]
for i in[0,2,4,5,6,14]:
 q=S.factor(S.sympify(data['sources'][i].replace('^','**')).subs(sub,simultaneous=True));q=S.together(q).as_numer_denom()[0];qq=S.Poly(q,LF,MP,f);assert set(qq.monoms()).issubset([(1,0,0),(0,1,0)]),(i,qq);row=[S.factor(qq.coeff_monomial(m))for m in[(1,0,0),(0,1,0)]];rows.append(row);indices.append(i);print('ROW',i,row,flush=True)
gcd=S.Integer(0)
for a,b in itertools.combinations(range(6),2):
 det=S.factor(rows[a][0]*rows[b][1]-rows[a][1]*rows[b][0]);gcd=S.gcd(gcd,det);print('MINOR',a,b,det,flush=True)
print('GCD',S.factor(gcd),'SECONDS',time.monotonic()-st,flush=True)
Path('work/5220_Sunit_odd_matrix_minors.json').write_text(json.dumps({'source_indices':indices,'matrix':[[str(v)for v in row]for row in rows],'minor_gcd':str(S.factor(gcd)),'seconds':time.monotonic()-st},indent=2)+'\n')
