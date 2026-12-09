from pathlib import Path
import json,gzip,sympy as s
v=s.symbols('v0:12');ell=s.Symbol('ell');d=json.loads(Path('work/3416_half_extra_linear_targets.json').read_text());raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));base=[s.sympify(c).subs(ell,s.Rational(1,2))for c,(sg,j)in zip(raw['forms'],raw['forms_origin'])if sg==1];Br=s.Matrix([[s.diff(f,x)for x in v]for f in base]);assert Br.rank()==3;proposed=[s.sympify(f)for f in d['primitive_forms']];minus=[]
for f in proposed:
 fp=f.subs({x:0 for x in v[5:]});fm=s.expand(f-fp);assert Br.col_join(s.Matrix([[s.diff(fp,x)for x in v]])).rank()==3
 minus.append(fm)
rr=s.Matrix([[s.diff(f,x)for x in v]for f in minus]);assert rr.rank()==5;R,piv=rr.rref();forms=[str(sum(c*x for c,x in zip(R[i,:],v)))for i in range(len(piv))];d['primitive_forms']=forms;d['origins']=[['half_minus_eigen',i]for i in range(len(forms))];d['status']='FIVE_MINUS_EIGEN_PROPOSALS_PLUS_THREE_PROVED_PLUS_PLANES';Path('work/3419_half_parity_linear_targets.json').write_text(json.dumps(d,indent=2)+'\n');print('PROJECTED_MINUS_RANK',len(forms),forms)
script=Path('work/3417_half_extra_linear_exact.py').read_text().replace('3416_half_extra_linear_targets.json','3419_half_parity_linear_targets.json').replace('3417_half_extra_linear_exact.json.gz','3420_half_minus_linear_exact.json.gz');Path('work/3420_half_minus_linear_exact.py').write_text(script)
