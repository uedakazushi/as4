from pathlib import Path
import json,itertools,time,functools
import sympy as S
st=time.monotonic();fam=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qi=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'))
x,y,p,A,B,f,C,D,j,z=S.symbols('x y p A B f C D j z');vv=S.symbols('v0:12');t=S.Symbol('t');V=list(vv);V[1]=A;V[3]=B;V[4]=0;V[5]=f;V[6]=C;V[8]=D;V[9]=j;V[11]=1;V[7]=x*f+y*j-(x*y+1)*p/4;V[0]=(x*y+3)*p/2-2*x*f-2*y*j
symbols={'x':x,'y':y,'t':t,**{str(q):q for q in vv}}
def parse(text):return S.sympify(text.replace('^','**'),locals=symbols)
rows=[[S.expand(parse(text).subs(t,0))for text in row]for row in fam['linear_rows']]
V[2]=S.expand(-sum(row*V[k]for k,row in enumerate(rows[1])if k!=2)/rows[1][2]);V[10]=S.expand(-sum(row*V[k]for k,row in enumerate(rows[2])if k!=10)/rows[2][10]);assert all(S.expand(sum(a*b for a,b in zip(row,V)))==0 for row in rows)
qs=qi['known_six_quadrics']+[row['quadric']for row in qi['records']]+[qi['reflected_quadric']];sub=dict(zip(vv,V));sub[t]=0;Q=[S.factor(parse(q).subs(sub,simultaneous=True))for q in qs]
print('S0_CHART_7FREE_VARS_Q15',len(Q),time.monotonic()-st,flush=True)
for i,q in enumerate(Q):print('Q',i,q,flush=True)
cm=[[S.Integer(0)]*12 for _ in range(12)]
for row,(a,b)in zip(fam['global_kernel_numerator'],itertools.combinations(range(12),2)):
 cm[a][b]=S.expand(sum(parse(co).subs(t,0)*v for co,v in zip(row,V)if co!='0'));cm[b][a]=-cm[a][b]
@functools.cache
def pf(ix):
 if not ix:return S.Integer(1)
 return S.expand(sum((-1)**(q+1)*cm[ix[0]][ix[q]]*pf(ix[1:q]+ix[q+1:])for q in range(1,len(ix))))
P=S.factor(pf(tuple(range(6))));print('P_S0',P,time.monotonic()-st,flush=True)
G=8*x**3-x*x*y*y-70*x*y+8*y**3+343
out={'variables':['x','y','p','A','B','f','C','D','j'],'V':[str(q)for q in V],'Q15':[str(q)for q in Q],'P':str(P),'Gamma':str(G),'C':[[str(q)for q in row]for row in cm],'seconds':time.monotonic()-st};Path('work/5133_global_Szero_chart_polynomial_setup.json').write_text(json.dumps(out,indent=2)+'\n')
