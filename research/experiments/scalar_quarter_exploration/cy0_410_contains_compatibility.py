import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'work');from gaussian_unit_kernel import gaussian_unit_kernel
from rect_minor import rect_minor,ordered_det
r=json.load(open('work/406_contains_affine_high.json'));z=s.symbols('z0:19');u,v,w,t=s.symbols('u v w t');ch={z[11]:0,z[0]:1024*(1-s.I)*u,z[1]:1024*(1-s.I)*v,z[2]:1024*(1-s.I)*w,z[3]:1024*(1-s.I)*t};unknown=[s.Symbol('F'+str(j))for j in r['remaining_F']]+[z[j]for j in [4,5,6,7,8,9,10,13]];poly=[s.expand(s.sympify(e).subs(ch,simultaneous=True))for e in r['compatibility']];M=s.Matrix(poly).jacobian(unknown).applyfunc(s.expand);assert(s.Matrix(poly)-M*s.Matrix(unknown)).applyfunc(s.expand)==s.zeros(len(poly),1);print('MATRIX',M.shape,flush=True);N=gaussian_unit_kernel(M,[u,v,w,t]);print('KERNEL',N.rows,flush=True);print('N',N,flush=True)
point={u:2,v:3,w:5,t:7};rr,cc=rect_minor(M,[u,v,w,t],point,len(unknown)-N.rows);md=ordered_det(M[rr,cc],[u,v,w,t]);print('MINOR',md,flush=True);Path('work/410_contains_compatibility.json').write_text(json.dumps({'unknown':list(map(str,unknown)),'M':[[str(e)for e in row]for row in M.tolist()],'N':[[str(e)for e in row]for row in N.tolist()],'rows':rr,'cols':cc,'det':str(md)},indent=2)+'\n')
