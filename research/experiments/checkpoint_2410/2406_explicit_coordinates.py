from pathlib import Path
src=Path('work/2403_binary_ramification_finite_flag.py').read_text();exec(compile(src[:src.index('data=json.loads')],'work/2403_coordinate_setup','exec'))
ff=mapF(ns['f']);k=K.from_sympy(s.I*s.sqrt(5));z=-K.convert(s.Rational(9,20))-K.convert(s.Rational(3,5))*k;assert z**3==ff
v=[K.zero]*12;v[1]=(K.one-rr)/4;v[2]=17*tt/10;v[8]=(K.one+3*rr)/8;v[9]=3*tt/20;v[11]=z
for j in [0,4,7]:v[j]=z*mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]))
for j in [3,5,6,10]:v[j]=mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))/z
values=[str(s.simplify(s.expand(K.to_sympy(c))))for c in v]
report={'status':'PASS','parameter':'sqrt7/2','r':'3i sqrt5/5','Z':str(s.simplify(s.expand(K.to_sympy(z)))),'v':values}
Path('work/2406_ramification_explicit_coordinates.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
