import json,sympy as s
from pathlib import Path
from itertools import combinations

def dump_lift(script,generators,targets,path):
 Path(path).unlink(missing_ok=True)
 return script+'ideal T='+targets+';matrix W=lift('+generators+',T);print(matrix('+generators+')*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+path+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n'
Path('work/328_c100_global_lift.sing').write_text(dump_lift('< "work/327_N3_c_100_data.sing";','I',','.join('(xi6*H['+str(j+1)+'])^'+str(e)for j,e in enumerate([1,2,2,1,1,2]))+', (xi6^2+xi2*xi9)^2','work/328_c100_global_witness.txt'))
Path('work/328_c100_open_lift.sing').write_text(dump_lift('< "work/328_c100_xi2_data.sing";','I','xi8*xi4,xi8*xi1,xi8*(xi7-xi8),xi8*(xi5+xi0*xi8)','work/328_c100_open_witness.txt'))
Path('work/328_c100_closed_lift.sing').write_text(dump_lift('< "work/328_c100_xi2_data.sing";ideal J=I,xi8;','J',','.join('xi4*H['+str(j+1)+']'for j in range(6)),'work/328_c100_closed_witness.txt'))
rec=json.loads(Path('work/328_c100_block_cert.json').read_text());B=s.Matrix(rec['B']);xx=s.symbols('xi:10');vs=[xx[j]for j in[0,1,3,4,5,7,8]];P=list(map(s.sympify,rec['P']));normals=[[s.sympify(v)for v in row]for row in rec['normals']];min3=sum(normals,[]);H=list(map(s.sympify,rec['H']));mon=sorted(set(m for v in min3+H for m,co in s.Poly(v,*vs).terms()));A=s.Matrix([[s.Poly(v,*vs).coeff_monomial(m)for v in min3]for m in mon]);HH=s.Matrix([[s.Poly(v,*vs).coeff_monomial(m)for v in H]for m in mon]);piv=A.rref()[1];sol=A[:,list(piv)].gauss_jordan_solve(HH)[0];W=s.zeros(40,6)
for k,j in enumerate(piv):W[j,:]=sol[k,:]
assert A*W==HH;rec['H_minor_coefficients']=[[str(v)for v in row]for row in W.tolist()]
det4=[s.expand(B[:,list(ix)].det())for ix in combinations(range(5),4)];quad=[s.sympify(v)for v in rec['targets']];powers=[1,1,1,2,1,1,1,1,1,1];targets=det4+[s.expand(q**e)for q,e in zip(quad,powers)];rec['det4']=list(map(str,det4));rec['normal_powers']=powers;rec['lift_targets']=list(map(str,targets))
def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,m)if e)or'1')for m,co in s.Poly(v,*vs).terms())or'0'
base='ring r=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';'
Path('work/328_c100_block_lift.sing').write_text(dump_lift(base,'I',','.join(sf(v)for v in targets),'work/328_c100_block_witness.txt'));Path('work/328_c100_block_cert.json').write_text(json.dumps(rec,indent=2)+'\n')
