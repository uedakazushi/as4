from pathlib import Path
import json,sympy as s
from itertools import combinations
slug='scalar_quarter_one_point_cubic_net_square_flags_excluded'
paths={'bchart':'380_R1_square_bchart_full_improved.json','cchart':'380_R1_square_cchart_full_improved.json','bcurve':'381_R1_square_bcurve_full_improved.json','c0':'381_R1_square_c0_full.json','bminus1':'383_R1_square_bcurve_minus1_full.json'}
records=[]
for tag,f in paths.items():
 rec=json.load(open('work/'+f));N=s.Matrix(rec['N']);n=N.rows;A=s.zeros(11);co=s.symbols('z0:'+str(n))
 for val,(j,l)in zip(N.T*s.Matrix(co),combinations(range(11),2)):A[j,l]=val;A[l,j]=-val
 D=s.diag(*([1]*5+[-s.I]*6));rec['C']=[[str(v)for v in row]for row in (D*A*D).applyfunc(s.expand).tolist()];rec['name']=tag;records.append(rec)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':records},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_ramified_net_square_flags_excluded.py').read_text();header=src[:src.index('p,q,r,k=s.symbols')].replace('scalar_quarter_one_point_ramified_net_square_flags_excluded',slug)
body='''
p,q,t,r,h,k=s.symbols('p q t r h k');pars=[p,q,t,r,h,k];ij=list(combinations(range(11),2));perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phaseinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phaseinv[j]*phaseinv[l]for j,l in ij]);D=s.diag(*([1]*5+[-s.I]*6))
P=[c*d,b*c+d*d,b*d+c*c]
def model(name):
 if name=='bchart':return[a*a,a*(b+r*c+h*d),c*d,b*c+d*d+p*a*d,b*d+c*c+q*a*c+t*a*d]
 if name=='cchart':return[a*a,a*(c+k*d),c*d+t*a*b+q*a*d,b*c+d*d+p*a*d,b*d+c*c]
 if name=='bcurve':return[a*a,a*(r*b+r*r*c+d),c*d,b*c+d*d+p*a*d,b*d+c*c+q*a*c+t*a*d]
 if name=='c0':return model('cchart')[:2]+[c*d+t*a*b+q*a*d,b*c+d*d+p*a*d,b*d+c*c] if False else [f.subs(k,0)for f in model('cchart')]
 if name=='bminus1':return[f.subs(r,-1)for f in model('bcurve')]
 raise ValueError(name)
def Mof(U):
 Z=s.Matrix.hstack(*map(tensor_quad,U),*K);return s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij])
proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());assert len(proof['families'])==5
expected={'bchart':(1,2,(h*r-1)**2/16384),'cchart':(3,64*k**3,-k/16384),'bcurve':(3,64*(r**3+1)**3,-(r**3+1)**4/32768),'c0':(3,1,-s.Rational(1,65536)),'bminus1':(3,4,-s.Rational(1,65536))}
'''
# Same all-parameter verification, with different models and no specialized complex coefficients.
loop=src[src.index("for rec in proof['families']:"):src.index('# Check all six original lift coefficients')]
start=loop.index(" name=rec['name']");end=loop.index(" assert all(s.expand")
loop=loop[:start]+" name=rec['name'];n,kdet,mdet=expected[name];U=model(name);M=Mof(U);Mp=M*colphase;bar=Mp.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));R=((Mp+bar)/2).applyfunc(s.expand)\n"+loop[end:]
body+=loop
body+='''
# Every square direction has b coefficient nonzero, or is c+kd, up to c,d exchange.
# Verify the two complete three-shear normalizations, including all six coefficients.
coeff=s.symbols('u0:6');db,dc,dd=s.symbols('db dc dd');delta=s.Matrix([db,dc,dd])
for name,ell,other,lead,piv,free in [('bchart',b+r*c+h*d,[c,d],b,[0,1,2],[3,4,5]),('cchart',c+k*d,[b,d],c,[2,4,5],[3,1,0])]:
 quot={lead:s.expand(lead-ell)};full=[a*a,a*ell]+[f+a*(coeff[2*j]*other[0]+coeff[2*j+1]*other[1])for j,f in enumerate(P)]
 diff=[s.expand((f.subs({b:b+db*a,c:c+dc*a,d:d+dd*a},simultaneous=True)-f)/a).subs(a,0).subs(quot,simultaneous=True).expand()for f in P];T=s.Matrix([f.coeff(vv)for f in diff for vv in other]).jacobian(delta);det=s.expand(T[piv,:].det());assert det in [s.Integer(1),s.Integer(-1)]
 shift=-T[piv,:].inv()*s.Matrix([coeff[j]for j in piv]);new=s.Matrix(coeff)+T*shift;assert all(s.expand(new[j])==0 for j in piv)
 target=[a*a,a*ell]+[s.expand(f+a*(new[2*j]*other[0]+new[2*j+1]*other[1]))for j,f in enumerate(P)];Q=s.Matrix.hstack(*map(tensor_quad,target));im=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs({b:b+shift[0]*a,c:c+shift[1]*a,d:d+shift[2]*a},simultaneous=True)))for f in full]);rr=list(Q.T.rref()[1]);base=(Q[rr,:].inv()*im[rr,:]).applyfunc(s.cancel);assert(Q*base-im).applyfunc(s.expand)==s.zeros(16,5)and s.expand(base.det())==1
 assert all(s.expand(f-g)==0 for f,g in zip(target,[f.subs(dict(zip([p,q,t],[new[j]for j in free])),simultaneous=True)for f in model(name)]));print('FULL_SHEAR_NORMALIZATION',name,flush=True)
# hr=1 is parameterized by r nonzero. The flagged quadratic span is identical after scaling a*ell by r.
U=model('bchart');V=model('bcurve');assert all(s.expand(f.subs(h,1/r)-g)==0 for j,(f,g)in enumerate(zip(U,V))if j!=1)and s.expand(r*U[1].subs(h,1/r)-V[1])==0
zz=s.Symbol('zz');ell=r*b+r*r*c+d;image=ell.subs({c:zz*c,d:zz*zz*d},simultaneous=True);difference=s.expand(image-zz*zz*ell.subs(r,zz*r));assert s.rem(difference,zz**3-1,zz)==0
assert s.factor(r**3+1)==(r+1)*(r*r-r+1)
# Thus r^3=-1 has a representative r=-1 under the already verified cubic net stabilizer.
assert json.loads((ROOT/'certificates/scalar_quarter_one_point_remaining_net_stabilizers_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,R1=<cd,bc+d²,bd+c²>,every flag containing a².','full_kernel_charts':5,'all_H_zero_count':5,'flag_cover':['b+rc+hd, all r,h','c+kd, all k; d by exchange'],'boundary_cover':['hr=1 parameterized by r nonzero','r³=-1 reduced to r=-1 by S3','k=0 separate full kernel'],'conclusion':'Every square-containing flag and every lift coefficient of R1 is excluded.','limitations':['Square-free R0 and R1 flags remain; independent audit and global classification incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: every R1 square-containing flag excluded')
'''
Path('code/verify_'+slug+'.py').write_text(header+body)
