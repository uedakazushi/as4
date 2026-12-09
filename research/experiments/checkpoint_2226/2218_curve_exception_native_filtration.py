from pathlib import Path
ns={};exec(Path('work/2213_curve_native_prescribed.py').read_text().rsplit('\nresult=certify',1)[0],ns);globals().update(ns)
# Specialize the full original tensor and prescribed global coordinates to z=2/sqrt(3).
dummy=s.Symbol('dummy',real=True);B0=GaussianMultivariateFunctionField(dummy);FF=NativeQuadraticFunctionField(B0,B0(3));zz=FF(s.Rational(2,3))*FF.generator

def evpoly(pp):return sum((FF(s.Rational(int(co.numerator),int(co.denominator)))*zz**int(mon[0])for mon,co in pp.to_dict().items()),FF.zero)
def evgauss(co):return(evpoly(co.real)+FF(s.I)*evpoly(co.imag))/evpoly(co.den)
def evsym(co):return evgauss(K0(co))
def evnative(co):assert not co.b;return evgauss(co.a)
ss={j:[[evsym(co)for co in row]for row in rows]for j,rows in spaces.items()};pp=[[evsym(co)for co in row]for row in points];cd={'representatives':{n:[{word:evnative(co)for word,co in row.items()}for row in rows]for n,rows in reps.items()},'coordinates':{n:[[evnative(co)for co in row]for row in M.data]for n,M in coords.items()}};ww=[evsym(co)for co in WW]
def constunit(co):assert co and co.den.total_degree()==0 and(not co.real or co.real.total_degree()==0)and(not co.imag or co.imag.total_degree()==0)
def modconst(co):
 def pol(pp):return sum(int(c.numerator)*pow(int(c.denominator)%73,-1,73)for mon,c in pp.to_dict().items())%73
 return(pol(co.real)+27*pol(co.imag))*pow(pol(co.den),-1,73)%73
def sample_special(co):return(modconst(co.a)+21*modconst(co.b))%73
res=certify(ww,FF,sample_special,73,ss,pp,filtration,9,unit_callback=constunit,coordinate_data=cd,unit_pivot_search=True);nn=res.pop('pivot_norms');res['constant_norm_count']=len(nn);Path('work/2218_curve_exception_native_filtration.json').write_text(json.dumps(res,indent=2)+'\n');print('SPECIAL_Z_SQUARED_4_OVER_3_KOSZUL_FILTRATION_PASS',len(nn),flush=True)
