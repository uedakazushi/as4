from pathlib import Path
import sys,json,gzip,time
import sympy as s
from flint import fmpq
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import Y
from exact_polynomial_span_blocks import modular_members_by_blocks
st=time.monotonic();lit=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_III_eight_plane_complete.json'))
witness=json.loads(gzip.decompress(Path(lit['witness_bundle']).read_bytes()))
ell=s.Symbol('ell',real=True);x,y,u,w=s.symbols('x y u w',real=True)
d=json.load(open(lit['uniform_certificate']));rec=next(r for r in d['charts']if r['chart']=='v_one')
N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y,'u':u,'w':w}).subs({x:1,y:ell,u:0,w:0})for c in row]for row in rec['polynomial_kernel']])
vp=[s.Matrix([s.sympify(v,locals={'ell':ell})for v in witness[k]])for k in ['first_candidate','second_candidate']]
slopes=[s.cancel((vp[1][i]-vp[0][i])/(-ell))for i in range(10)]
parameter=s.Rational(sys.argv[1])if len(sys.argv)>1 else s.Integer(2)
nn=native_pfaffians(N.subs(ell,parameter),(),());ctx=nn['context'];gg=ctx.gens();P=nn['SS'];indices=[1,2,3,4,5,7,8,9]
forms=[gg[i]-ctx.constant(fmpq(str(vp[0][i].subs(ell,parameter))))*gg[10]-ctx.constant(fmpq(str(slopes[i].subs(ell,parameter))))*gg[11]for i in indices]
R,*rv=s.ring(ctx.names(),s.QQ)
def convert(p):return R.from_dict({m:s.QQ(int(c.numerator),int(c.denominator))for m,c in p.to_dict().items()})
polys=[convert(p)for ix,p in nn['sources']];targets=[convert(P*f)for f in forms]
print('SETUP',parameter,time.monotonic()-st,flush=True)
members,blocks=modular_members_by_blocks(polys,targets,65537)
report={'parameter':str(parameter),'target':'P*psi_i','necessary_planes':indices,'members_GF65537':[indices[j]for j in members],'blocks':blocks,'seconds':time.monotonic()-st,'discovery_only':True}
Path('work/5258_formIII_generic_planes_'+str(parameter).replace('/','_')+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
