import sys,random,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from flint import fmpq_mpoly_ctx,fmpq
from exact_msolve_input import write_msolve_input,write_native_msolve_input
names=['x','y','z'];variables=s.symbols('x y z');ctx=fmpq_mpoly_ctx.get(tuple(names),ordering='lex');rng=random.Random(1870);native=[];symbolic=[]
for case in range(40):
 terms={}
 for k in range(10):terms[tuple(rng.randrange(4) for j in range(3))]=fmpq(rng.randrange(-13,14),rng.choice([1,2,3,5,7]))
 pp=ctx.from_dict(terms);native.append(pp);symbolic.append(sum(s.Rational(int(co.numerator),int(co.denominator))*s.prod(v**e for v,e in zip(variables,mon)) for mon,co in pp.to_dict().items()))
for characteristic in [0,1009]:
 a='work/1870_old_'+str(characteristic)+'.in';b='work/1870_native_'+str(characteristic)+'.in';write_msolve_input(a,variables,symbolic,characteristic);write_native_msolve_input(b,names,native,characteristic);assert Path(a).read_bytes()==Path(b).read_bytes()
Path('work/1870_serializer_control.json').write_text(json.dumps({'status':'PASS','exact_byte_controls':80,'polynomials_per_characteristic':40,'characteristics':[0,1009],'independent_backend':'legacy SymPy exact polynomial expansion/constant denominator clearing/roundtrip versus native coefficient dictionary + flat grammar'},indent=2)+'\n');print('PASS native serializer matches legacy independent Sympy backend byte-for-byte on80 expanded rational polynomials',flush=True)
