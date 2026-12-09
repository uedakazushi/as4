import json,sympy as s
from pathlib import Path
from itertools import combinations

def lift(script,targets,path):
 Path(path).unlink(missing_ok=True)
 return script+'ideal T='+targets+';matrix W=lift(I,T);print(matrix(I)*W-matrix(T));int aa,bb;for(aa=1;aa<=nrows(W);aa++){for(bb=1;bb<=ncols(W);bb++){if(W[aa,bb]!=0){write("'+path+'",string(aa)+"|"+string(bb)+"|"+string(W[aa,bb]));}}}quit;\n'
for name,gs in [('xi2',[4,6,8,9]),('xi6',[4,5,8])]:
 targets=','.join('xi'+str(g)+'*H['+str(j+1)+']'for g in gs for j in range(6));Path('work/329_c000_'+name+'_lift.sing').write_text(lift('< "work/329_c000_'+name+'_data.sing";',targets,'work/329_c000_'+name+'_witness.txt'))
rec=json.loads(Path('work/329_c000_block_cert.json').read_text());B=s.Matrix(rec['B']);xx=s.symbols('xi:10');vs=[xx[j]for j in[0,1,3,4,5,7,8]];P=list(map(s.sympify,rec['P']));normals=[[s.sympify(v)for v in row]for row in rec['normals']];min3=sum(normals,[]);H=list(map(s.sympify,rec['H']));mon=sorted(set(m for v in min3+H for m,co in s.Poly(v,*vs).terms()));A=s.Matrix([[s.Poly(v,*vs).coeff_monomial(m)for v in min3]for m in mon]);HH=s.Matrix([[s.Poly(v,*vs).coeff_monomial(m)for v in H]for m in mon]);piv=A.rref()[1];sol=A[:,list(piv)].gauss_jordan_solve(HH)[0];W=s.zeros(40,6)
for k,j in enumerate(piv):W[j,:]=sol[k,:]
assert A*W==HH;rec['H_minor_coefficients']=[[str(v)for v in row]for row in W.tolist()];det4=[s.expand(B[:,list(ix)].det())for ix in combinations(range(5),4)];rec['det4']=list(map(str,det4));assert all(s.sympify(v)==0 for v in rec['targets'])
def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,m)if e)or'1')for m,co in s.Poly(v,*vs).terms())or'0'
base='ring r=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';'
Path('work/329_c000_block_lift.sing').write_text(lift(base,','.join(sf(v)for v in det4),'work/329_c000_block_witness.txt'));Path('work/329_c000_block_cert.json').write_text(json.dumps(rec,indent=2)+'\n')
