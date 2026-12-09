"""Exclude the final x0=x15=0 stratum of the double-simple CY projection.
The decisive obstructions occur in degrees five and seven, not just degree four.
All arithmetic exact. Independent audit pending; novelty unsearched.
"""
from pathlib import Path
import json
import sympy as s
from verify_cy_zero_commutators_double_simple_nonzero_complete import setup
from verify_cy_zero_commutators_curvilinear_three_one_complete import eliminate
from exact_multivariate_hilbert import hilbert,FractionField
from exact_gaussian_hilbert import GaussianField

def unit_eliminate(D,initial,k,domain=s.QQ):
 """Only rational constants times powers of the assumed nonzero k are inverted."""
 base=dict(initial)
 def sub(f):
  for _ in range(30):
   ff=f.subs(base,simultaneous=True)
   if ff==f:return s.cancel(ff)
   f=ff
  raise AssertionError('substitution cycle')
 while True:
  DD=D.applyfunc(sub);eqs=[s.factor(f) for f in dict.fromkeys(DD) if f!=0];found=False
  for f in eqs:
   for var in sorted(f.free_symbols-{k},key=str):
    pol=s.Poly(f,var)
    if pol.degree()!=1:continue
    lc=s.factor(pol.LC());n,den=lc.as_numer_denom()
    if lc.free_symbols<={k} and len(s.Poly(n,k).terms())==len(s.Poly(den,k).terms())==1:
     base[var]=s.cancel(-pol.TC()/lc);found=True;break
   if found:break
  if not found:break
 base={v:sub(s.sympify(val)) for v,val in base.items()};vs=sorted(set().union(*(f.free_symbols for f in eqs)),key=str);iv=s.symbols('inverse_unit');polys=[s.together(f).as_numer_denom()[0] for f in eqs]+[iv*k-1];G=s.groebner(polys,iv,*vs,order='grevlex',domain=domain)
 return base,DD,G

NORMAL_DATA={'vector_zerogeneric': {'x0': '0', 'x6': '1', 'x1': '0', 'x10': '1', 'x3': 'I/8', 'x4': 'I/8', 'x5': 'I/8', 'x15': '0', 'x7': '0', 'x11': '0', 'x12': '0', 'g': '-1/8', 'x16': '-1/32', 'x17': '-1/32', 'x13': '0', 'x14': '-I*h/4 + I/4', 'x18': '1/(16*h)', 'x19': '0', 'x9': 'I/4', 'x20': '(I*h - 2*I)/(128*h)', 'x2': 'h', 'x8': '-I/(4*h)'}, 'vector_zero-1': {'x0': '0', 'x6': '1', 'x1': '0', 'x10': '1', 'x3': 'I/8', 'x4': 'I/8', 'x5': 'I/8', 'x15': '0', 'x7': '0', 'x11': '0', 'x12': '0', 'g': '-1/8', 'x16': '-1/32', 'x17': '-1/32', 'x13': '(-2*I - sqrt(2)*I)/(8*sqrt(2) + 12)', 'x14': '0', 'x18': '-1/(16 + 16*sqrt(2))', 'x19': '0', 'x9': '(-5*sqrt(2)*I - 7*I)/(8*sqrt(2) + 12)', 'x20': '-I/128', 'x2': '-sqrt(2) - 1', 'x8': '-I/((-4*sqrt(2) - 4)*(-sqrt(2) - 1))'}, 'vector_zero1': {'x0': '0', 'x6': '1', 'x1': '0', 'x10': '1', 'x3': 'I/8', 'x4': 'I/8', 'x5': 'I/8', 'x15': '0', 'x7': '0', 'x11': '0', 'x12': '0', 'g': '-1/8', 'x16': '-1/32', 'x17': '-1/32', 'x13': '(-sqrt(2)*I + 2*I)/(-12 + 8*sqrt(2))', 'x14': '0', 'x18': '1/(-16 + 16*sqrt(2))', 'x19': '0', 'x9': '(-5*sqrt(2)*I + 7*I)/(-12 + 8*sqrt(2))', 'x20': '-I/128', 'x2': '-1 + sqrt(2)', 'x8': '-I/((-4 + 4*sqrt(2))*(-1 + sqrt(2)))'}, 'vector_nonzerogeneric': {'x0': '0', 'x6': '1', 'x1': '0', 'x10': '1', 'x3': 'I/8', 'x4': 'I/8', 'x5': 'I/8', 'x15': '0', 'x13': '-8*I*h**2 + I/4', 'x11': 'h', 'x12': 'h', 'g': '-1/8', 'x16': '-1/32', 'x17': '-1/32', 'x18': 'I*h/4', 'x14': '(-128*I*h**3 + 1)/(16*h)', 'x19': '(16*I*h**2 - I)/(64*h)', 'x20': '(-2*I*h - 1)/(256*h)', 'x9': '-8*I*h**2', 'x2': '-4*I*h', 'x7': 'h', 'x8': '-8*I*h**2 - h + I/4'}, 'vector_nonzero-1': {'x0': '0', 'x6': '1', 'x1': '0', 'x10': '1', 'x3': 'I/8', 'x4': 'I/8', 'x5': 'I/8', 'x15': '0', 'x13': '3*sqrt(2)*I/4 + 5*I/4', 'x11': '-sqrt(2)*I/4 - I/4', 'x12': '-sqrt(2)*I/4 - I/4', 'g': '-1/8', 'x16': '-1/32', 'x17': '-1/32', 'x18': '1/16 + sqrt(2)/16', 'x14': '(9*sqrt(2)*I + 15*I)/(4 + 4*sqrt(2))', 'x19': '(sqrt(2) + 2)/(8 + 8*sqrt(2))', 'x20': 'I/128', 'x9': '(9*sqrt(2)*I + 14*I)/(4 + 4*sqrt(2))', 'x2': '-sqrt(2) - 1', 'x7': '-sqrt(2)*I/4 - I/4', 'x8': '-8*I*(-sqrt(2)*I/4 - I/4)**2'}, 'vector_nonzero1': {'x0': '0', 'x6': '1', 'x1': '0', 'x10': '1', 'x3': 'I/8', 'x4': 'I/8', 'x5': 'I/8', 'x15': '0', 'x13': '-3*sqrt(2)*I/4 + 5*I/4', 'x11': '-I/4 + sqrt(2)*I/4', 'x12': '-I/4 + sqrt(2)*I/4', 'g': '-1/8', 'x16': '-1/32', 'x17': '-1/32', 'x18': '1/16 - sqrt(2)/16', 'x14': '(-15*I + 9*sqrt(2)*I)/(-4 + 4*sqrt(2))', 'x19': '(-2 + sqrt(2))/(-8 + 8*sqrt(2))', 'x20': 'I/128', 'x9': '(-14*I + 9*sqrt(2)*I)/(-4 + 4*sqrt(2))', 'x2': '-1 + sqrt(2)', 'x7': '-I/4 + sqrt(2)*I/4', 'x8': '-8*I*(-I/4 + sqrt(2)*I/4)**2'}, 'upper_m1': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '1', 'x4': '0', 'x7': '0', 'x11': '0', 'x12': 'h', 'x15': '0', 'x1': '1', 'g': '0', 'x13': '-I/2', 'x14': 'h + 1/16', 'x17': '0', 'x19': '1/8', 'x18': '0', 'x20': '1/4', 'x16': 'I/2', 'x2': '0', 'x5': 'h', 'x8': '1/(16*h)', 'x9': '0'}, 'zero_n00_r0': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '0', 'x2': '0', 'g': '0', 'x12': '-1/16', 'x17': '0', 'x11': '0', 'x14': '0', 'x19': '0', 'x13': '0', 'x9': '0', 'x16': '0', 'x18': '0', 'x20': '1'}, 'zero_n00_rplus': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '0', 'x2': '0', 'g': '0', 'x12': '0', 'x17': '0', 'x11': '-1/4', 'x14': '0', 'x19': '0', 'x13': '-1/4', 'x9': '1/4', 'x16': '0', 'x18': '1', 'x20': '0'}, 'zero_n00_rminus': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '0', 'x2': '0', 'g': '0', 'x12': '0', 'x17': '0', 'x11': '1/4', 'x14': '0', 'x19': '0', 'x13': '1/4', 'x9': '-1/4', 'x16': '0', 'x18': '1', 'x20': '0'}, 'zero_n00_p': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '0', 'x2': '0', 'g': '0', 'x12': '-1/12', 'x17': 'sqrt(3)*I/6', 'x11': '-sqrt(3)*I/12', 'x14': '0', 'x19': 'sqrt(3)*I/6', 'x13': '-sqrt(3)*I/12', 'x9': 'sqrt(3)*I/12', 'x16': '1', 'x18': '-1', 'x20': '2'}, 'zero_d01': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '0', 'x12': '0', 'x11': '1/4', 'x9': '0', 'x1': '0', 'x2': '1', 'g': '0', 'x16': '0', 'x17': '0', 'x8': '0', 'x13': '1/2', 'x14': '-4', 'x20': '0', 'x18': '0', 'x19': '1'}, 'zero_d10': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '0', 'x12': '0', 'x11': '1/4', 'x9': '0', 'x1': '1', 'x2': '0', 'g': '0', 'x16': '0', 'x17': '0', 'x18': '1/4', 'x13': '1/2', 'x20': '0', 'x14': '0', 'x8': '1', 'x19': '0'}, 'zero_d11_family': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '0', 'x12': '0', 'x11': '1/4', 'x9': '0', 'x1': '1', 'x2': '1', 'g': '0', 'x16': '0', 'x17': '0', 'x18': 'h/4', 'x13': '1/2', 'x20': '0', 'x14': 'h', 'x8': 'h', 'x19': '-h/4'}, 'zero_d11_single': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '0', 'x12': '0', 'x11': '1/4', 'x9': '0', 'x1': '1', 'x2': '1', 'g': '0', 'x16': '0', 'x17': '0', 'x18': '1/16', 'x13': '0', 'x20': '-1/64', 'x14': '-1/4', 'x8': '1/4', 'x19': '1/16'}, 'zero_n01_equal': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '0', 'x2': '1', 'g': '0', 'x12': 'h**2 - 1/16', 'x17': '0', 'x16': '0', 'x11': 'h', 'x14': '2*h**2 - 1/16', 'x19': '-h/16', 'x20': '1/256', 'x13': 'h', 'x9': 'h', 'x18': '1/16'}, 'zero_n01_zero': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '0', 'x2': '1', 'g': '0', 'x12': '-1/16', 'x17': '0', 'x16': '0', 'x11': '0', 'x14': '-h', 'x19': '0', 'x20': 'h/16', 'x13': '0', 'x9': '0', 'x18': 'h'}, 'zero_n01_conic': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '0', 'x2': '1', 'g': '0', 'x12': '(16*h**4 - 8*h**2 + 1)/(256*h**2)', 'x17': '0', 'x16': '0', 'x11': '(-4*h**2 - 1)/(16*h)', 'x14': '(16*h**4 - 8*h**2 + 1)/(128*h**2)', 'x19': '(16*h**4 - 8*h**2 + 1)/(256*h)', 'x20': '0', 'x13': '-h/4 - 1/(16*h)', 'x9': '3*h/4 - 1/(16*h)', 'x18': '1/16 - h**2/4'}, 'zero_n1_nonzero': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '1', 'x9': 'u**3/(-u**2 + z)', 'g': '0', 'x16': '0', 'x12': '(-u**4 + 16*u**2*z**2 + 2*u**2*z - z**2)/(16*u**4 - 32*u**2*z + 16*z**2)', 'x17': '0', 'x11': 'u*z/(-u**2 + z)', 'x14': '(-u**6 + 16*u**4*z**2 + 2*u**4*z - u**2*z**2 + 16*z**4)/(16*u**4*z - 32*u**2*z**2 + 16*z**3)', 'x19': '-z**2/(-u**2 + z)', 'x13': 'u**3/(-u**2 + z)', 'x18': 'u', 'x20': 'z', 'x2': '-u*z/(u**2 - z) + u/(16*z)'}, 'zero_n1_zero': {'x0': '0', 'x6': '0', 'x10': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x15': '0', 'x7': '1', 'x8': '0', 'x1': '1', 'x20': '0', 'g': '0', 'x16': '0', 'x12': '(16*h**4 - 8*h**2 + 1)/(256*h**2)', 'x17': '0', 'x11': '(-4*h**2 - 1)/(16*h)', 'x14': '(16*h**4 - 8*h**2 + 1)/(128*h**2)', 'x19': '(-4*h**2*u + u)/(16*h)', 'x13': '-h/4 - u - 1/(16*h)', 'x9': '3*h/4 - u - 1/(16*h)', 'x18': 'u', 'x2': '(-4*h**3 + 4*h**2*u + h - u)/(16*h*u)'}, 'upper_m0': {'x0': '0', 'x1': '0', 'x2': '1', 'x3': '1', 'x4': '0', 'x5': 'h', 'x6': '0', 'x7': '0', 'x8': '1/(16*h)', 'x9': 'I/2', 'x10': '0', 'x11': '0', 'x12': 'h', 'x13': '0', 'x14': 'h + 1/16', 'x15': '0', 'x16': '0', 'x17': 'I*h/2', 'x18': '1/8', 'x19': 'I*h/2', 'x20': '-h/4', 'g': '0'}, 'zero_d00': {'x0': '0', 'x1': '0', 'x2': '0', 'x3': '0', 'x4': '0', 'x5': '0', 'x6': '0', 'x7': '0', 'x8': '0', 'x9': '0', 'x10': '0', 'x11': '1/4', 'x12': '0', 'x13': '1/2', 'x14': '0', 'x15': '0', 'x16': '0', 'x17': '0', 'x18': 'u', 'x19': 'v', 'x20': '0', 'g': '0'}}

def main():
 x,g,U,Km,A,AP,B,C,J,D,R=setup();reductions=[];zero={x[0]:0,x[15]:0}
 def run(name,initial,unit=None,domain=s.QQ,cons=(),empty=False):
  if unit is None:
   base,DD,eqs,vs=eliminate(D,initial);G=s.groebner(eqs,*(vs or [s.Symbol('unused')]),order='grevlex',domain=domain)
  else:base,DD,G=unit_eliminate(D,initial,unit,domain)
  if empty:assert list(G)==[1]
  for f in cons:assert G.reduce(s.expand(f))[1]==0
  reductions.append({'name':name,'domain':str(domain),'unit':str(unit),'eliminated':{str(k):str(v) for k,v in base.items()},'residual_matrix':str(DD),'Groebner_basis':list(map(str,G)),'consequences':list(map(str,cons))})
  return base,DD,G
 def same_ideal(DD,target,vs,domain=s.QQ,unit=None):
  polys=[s.together(f).as_numer_denom()[0] for f in dict.fromkeys(DD) if f!=0]
  if unit is not None:
   iv=s.symbols('inverse_unit');vs=[iv,*vs];polys+=[iv*unit-1];target=[*target,iv*unit-1]
  assert s.groebner(polys,*vs,order='grevlex',domain=domain)==s.groebner(target,*vs,order='grevlex',domain=domain)
 # The already determined full stabilizer makes x6=1,x1=0 when its vector
 # (x6,x10) is nonzero. The remaining torus makes x10=0 or1.
 run('vector_one',{**zero,x[6]:1,x[1]:0,x[10]:0},empty=True)
 base,DD,eqs,vs=eliminate(D,{**zero,x[6]:1,x[1]:0,x[10]:1});assert any(s.expand(f-(64*x[5]**2+1)/8)==0 for f in eqs)
 reductions.append({'name':'vector_both','eliminated':{str(k):str(v) for k,v in base.items()},'residual_matrix':str(DD),'constant_factor':'64*x5^2+1=0'})
 assert base[x[3]]==base[x[4]]==x[5] and base[x[11]]==base[x[12]]==x[7]
 # It is enough to compute k=i/8: conjugation of the exact QQ(i)
 # matrices gives the identical obstruction for k=-i/8.
 kk=s.I/8;vec={**zero,x[6]:1,x[10]:1,x[1]:0,x[3]:kk,x[4]:kk,x[5]:kk}
 run('vector_zero_x7_zero_x2',{**vec,x[7]:0,x[2]:0},domain=s.QQ_I,empty=True)
 base,DD,G=run('vector_zero_x7',{**vec,x[7]:0},unit=x[2],domain=s.QQ_I)
 a=x[2]*x[8]+s.I/4
 same_ideal(DD,[a*(x[2]**2+2*x[2]-1),a*(x[2]**2*x[8]+s.I/4)],[x[2],x[8]],s.QQ_I,x[2])
 base,DD,G=run('vector_nonzero_x7',{**vec,x[13]:x[7]+x[8]},unit=x[7],domain=s.QQ_I)
 a=x[7]**2-s.I*x[7]/8-s.I*x[8]/8-s.Rational(1,32)
 same_ideal(DD,[(x[7]**2+s.I*x[7]/2+s.Rational(1,16))*a,(x[7]**2-s.I*x[8]/8)*a],[x[7],x[8]],s.QQ_I,x[7])
 # Vanishing vector, nonzero upper block.
 init={**zero,x[6]:0,x[10]:0}
 GG=s.groebner([D[i,j].subs(init) for i,j in [(1,1),(1,2),(2,2)]],x[3],x[4],x[5],x[7],x[11],x[12],domain=s.QQ)
 assert GG.reduce(x[4]*(x[4]**2-x[3]*x[5]))[1]==0
 run('upper_nonzero_x4',{**init,x[3]:1,x[5]:x[4]**2,x[7]:0,x[11]:x[4],x[12]:2*x[4]**2},unit=x[4],empty=True)
 m={**init,x[3]:1,x[4]:0,x[7]:0,x[11]:0,x[12]:x[5]}
 run('upper_x1_zero',{**m,x[1]:0},cons=[x[16],x[18]+8*x[2]*x[20]*x[8],x[19]+4*x[2]*x[20]*x[9],x[2]**2*x[20]+x[5]/4,x[5]*x[8]-s.Rational(1,16),x[9]**2+s.Rational(1,4)])
 run('upper_x1_nonzero',{**m,x[1]:1},cons=[x[16]**2+s.Rational(1,4),x[2],x[5]*x[8]-s.Rational(1,16),x[9]])
 # Zero upper block. The three equations x1*x16=x2*x17=0 and
 # x2*x16+x1*x17=0 imply both cross products vanish at every field point.
 # Thus x11^2-x7*x12=1/16. If x7 or x12 is nonzero use W,T,N
 # to set x7=1,x8=0; otherwise use x11=1/4,x9=0.
 zz={**init,x[3]:0,x[4]:0,x[5]:0}
 assert s.expand(D[1,3].subs(zz)-2*x[1]*x[16])==0
 assert s.expand(D[2,4].subs(zz)-2*x[2]*x[17])==0
 assert s.expand((D[1,4]+D[2,3]).subs(zz)-2*x[2]*x[16]-2*x[1]*x[17])==0
 for a,b in [(0,0),(0,1),(1,0),(1,1)]:
  base,DD,G=run('diagonal_'+str(a)+str(b),{**zz,x[7]:0,x[12]:0,x[11]:s.Rational(1,4),x[9]:0,x[1]:a,x[2]:b})
  if (a,b)==(0,1):assert G.reduce(x[18]**2)[1]==0
  if (a,b)==(1,0):assert G.reduce(x[19]**2)[1]==0
  if (a,b)==(1,1):
   same_ideal(DD,[(4*x[19]-x[8])*(4*x[19]+x[8]),x[8]*(4*x[19]+x[8])*(8*x[19]+2*x[8]-1)],[x[19],x[8]])
 nn={**zz,x[7]:1,x[8]:0}
 base,DD,G=run('zero_n00',{**nn,x[1]:0,x[2]:0})
 same_ideal(DD,[x[16]*(48*x[9]**2+1),(x[16]+x[18])*(16*x[9]**2-1),x[9]*(2*x[16]*x[18]+x[20])],[x[16],x[18],x[20],x[9]])
 base,DD,G=run('zero_n01',{**nn,x[1]:0,x[2]:1})
 aa,rr,uu=x[13],x[9],x[18];f=-12*aa*aa+8*aa*rr+4*rr*rr+1
 same_ideal(DD,[8*uu*(3*aa+rr)-aa-rr,uu*(rr-aa)*f],[aa,rr,uu])
 base,DD,G=run('zero_n1_nonzero_z',{**nn,x[1]:1,x[9]:x[13]},unit=x[20])
 uu,zz0,tt=x[18],x[20],x[2]
 same_ideal(DD,[-uu**3+16*uu**2*tt*zz0+16*uu*zz0**2+uu*zz0-16*tt*zz0**2],[uu,zz0,tt],unit=zz0)
 # If u^2=z!=0, that last polynomial becomes 16*u*z^2 !=0.
 base,DD,G=run('zero_n1_zero_z',{**nn,x[1]:1,x[20]:0})
 # At u=0 the actual b^2 relation excludes the point. At u!=0, the
 # factored second equation gives a rational conic parameter h=r-a!=0.
 hh,uu=s.symbols('h u');vals={x[13]:-hh/4-uu-1/(16*hh),x[9]:3*hh/4-uu-1/(16*hh),x[18]:uu}
 eqs=list(dict.fromkeys(s.factor(v.subs(vals,simultaneous=True)) for v in DD if v!=0));sol=s.solve(eqs,x[2])
 assert s.cancel(sol[x[2]]-(-4*hh**3+4*hh**2*uu+hh-uu)/(16*hh*uu))==0
 # The converse substitution is checked below for every retained candidate.
 square=dict.fromkeys(x[15:21],0)
 assert R[:,0].subs(square)==U[:,0]
 # Check the field wrapper independently on a generator and a nontrivial
 # rational expression before using it for matrix arithmetic.
 K=GaussianField([hh])
 for val in [s.I,hh+s.I,(hh+s.I)/(hh-s.I)]:
  assert K.from_sympy(val)*K.from_sympy(1/val)==K.one
 normals={name:{s.Symbol(k):s.sympify(v) for k,v in vals.items()} for name,vals in NORMAL_DATA.items()}
 excluded={}
 for name,vals in normals.items():
  assert D.subs(vals,simultaneous=True).applyfunc(s.simplify)==s.zeros(6),(name,'residual')
  RR=R.subs(vals,simultaneous=True);symbols=sorted(set().union(*(s.sympify(v).free_symbols for v in vals.values())),key=str)
  if name=='zero_n00_p':K=s.QQ.algebraic_field(s.sqrt(-3))
  elif name.startswith('vector_') and not name.endswith('generic'):K=s.QQ.algebraic_field(s.I,s.sqrt(2))
  elif any(s.sympify(v).has(s.I) for v in vals.values()):K=GaussianField(symbols or [hh])
  else:K=FractionField(symbols or [hh])
  if name.startswith('vector_'):degree,expected=(5,57) if name.endswith('generic') else (4,36)
  elif name.startswith('upper_'):degree,expected=7,123
  elif name=='zero_n00_p':degree,expected=5,60
  elif name=='zero_n00_r0':degree,expected=4,39
  elif name in ['zero_n00_rplus','zero_n00_rminus','zero_d01','zero_d10']:degree,expected=3,23
  elif name=='zero_d00':degree,expected=3,22
  elif name.startswith('zero_d11'):degree,expected=3,21
  else:degree,expected=4,42 if name in ['zero_n01_conic','zero_n1_zero'] else 39
  rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)]
  print('EXCLUDE',name,'degree',degree,flush=True);dims,rep=hilbert(rels,K,degree)
  assert dims[-1]==expected and expected>s.binomial(degree+3,3),(name,dims,expected)
  excluded[name]={'coefficients':NORMAL_DATA[name],'dimensions':dims,'target_last_dimension':int(s.binomial(degree+3,3)),'exact_quotient_reports':rep,'scope':'Every allowed specialization, by generic-rank upper bound of the original full word relation matrix. Algebraic-conjugate coefficient choices have identical ranks.'}
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Entire invariant x0=x15=0 stratum of finite base partition 2+1+1 is empty among target AS-regular algebras','reductions':reductions,'excluded_families':excluded,'decisive_high_degree_obstructions':{'vector_generic':'dimension A5=57, target56','zero_n00_p':'dimension A5=60, target56','upper_m0_and_m1':'dimension A7=123, target120'},'consequence':'Together with verifiers227 and228, the entire finite-base partition211 projection is classified.','limitations':['Partition1111, CI(2,3),CI(2,4), and global classification remain incomplete.','Independent audit and novelty search incomplete.']}
 Path('certificates/cy_zero_commutators_double_simple_final_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: final double-simple zero stratum excluded, including degree-five and degree-seven obstructions; full partition211 coverage completed')
if __name__=='__main__':main()
