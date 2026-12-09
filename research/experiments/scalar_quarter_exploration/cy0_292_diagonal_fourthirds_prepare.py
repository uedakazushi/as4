import json,sympy as s
from pathlib import Path
src=json.load(open('work/292_diagonal_data.json'));y=s.symbols('y');pp=[s.sympify(p)for p in src['pfaffians']];H=[s.sympify(p)for p in src['H']]
vs=s.symbols(' '.join(src['variables']))
def sing(p):
 return '+'.join('('+str(co)+')*'+('*'.join(str(v)+'^'+str(e)for v,e in zip(vs,ex)if e)or'1')for ex,co in s.Poly(p,*vs).terms())
for name,value in [('fourthirds',s.Rational(4,3))]:
 pvals=[s.expand(p.subs(y,value))for p in pp];hvals=[s.expand(p.subs(y,value))for p in H]
 text='LIB "primdec.lib";\nring r=0,('+','.join(src['variables'])+'),dp;\nshort=0;option(redSB);option(redTail);\nideal I='+','.join(sing(p)for p in pvals)+';\nideal H='+','.join(sing(p)for p in hvals)+';\nideal G=std(I);print("GB_READY");print(size(G));print(reduce(ideal(H[1]^2,H[2]^2),G));\n'
 if name=='two':text+='''ideal J0=sat(I,ideal(H[1]));ideal J1=sat(I,ideal(H[2]));print("SAT0");print(J0);print("SAT1");print(J1);write("work/292_diagonal_two_sat0.txt",J0);write("work/292_diagonal_two_sat1.txt",J1);
ring ri=(0,ii),(z0,z1,z2,z3,z5,z7,z9),dp;minpoly=ii^2+1;short=0;ideal K0=imap(r,J0);ideal K1=imap(r,J1);list L0=minAssGTZ(K0);list L1=minAssGTZ(K1);print("MINASS0");print(L0);print("MINASS1");print(L1);
'''
 text+='quit;\n';Path('work/292_diagonal_'+name+'.sing').write_text(text)
