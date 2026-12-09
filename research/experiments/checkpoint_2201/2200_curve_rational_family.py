import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
z=s.Symbol('z',real=True);t=s.Symbol('t',real=True);rec=json.load(open('work/2193_curve_global_seven_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'t':t})for co in row]for row in rec['kernel']]);tz=z-z**3;values=s.Matrix([1-2*z*z,1,z*(z*z+1)/2,2,-1-4*z*z,z*(5-3*z*z)/2,s.Rational(1,3)/z-3*z+5*z**3-2*z**5]);column=(3*z*N.subs(t,tz)*values).applyfunc(s.cancel).applyfunc(s.expand);assert all(s.fraction(co)[1].is_number for co in column);data=native_pfaffians(column,(z,),());nonzero=[(ix,str(pp))for ix,pp in data['sources']if pp];P=data['SS'];terms=P.to_dict();pcoef={mon[1]:s.Rational(str(co))for mon,co in terms.items()};expr=sum(co*z**e for e,co in pcoef.items());print('RATIONAL_FAMILY_ALL_ORIGINAL_PF_NONZERO_COUNT',len(nonzero),flush=True);print('RATIONAL_FAMILY_P_FACTOR',s.factor(expr),flush=True)
if nonzero:print('FIRST_NONZERO_PF',nonzero[0],flush=True)
Path('work/2200_curve_rational_family.json').write_text(json.dumps({'scope':'Proposedrationalfamily;onlycandidateclaimifalloriginal495Pfzero. No AS/Koszulproofyet.','t':str(tz),'values':list(map(str,values)),'scaled_kernel_column':list(map(str,column)),'nonzero_pf_count':len(nonzero),'first_nonzero':nonzero[:1],'P_scaled':str(s.factor(expr))},indent=2)+'\n')
