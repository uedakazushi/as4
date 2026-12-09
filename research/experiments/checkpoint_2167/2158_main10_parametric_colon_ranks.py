from pathlib import Path
ns={};exec(Path('work/2151_main10_filtration_search.py').read_text().split('points=')[0],ns);globals().update(ns);k=s.Symbol('k',real=True);F=s.QQ_I.frac_field(k)
def multiplication(n,vec):
 vv=[]
 for word in words[n]:
  row=[F.zero]*dims[n+1]
  for j,co in enumerate(vec):
   if co:
    rr=coord[n+1].extract([4*word+j],list(range(dims[n+1]))).to_list()[0];row=[a+F.from_sympy(co)*F.convert(b,K) for a,b in zip(row,rr)]
  vv.append(row)
 return DM(vv,(len(vv),dims[n+1]),F)
for sign in [1,-1]:
 J=[0,0,1,sign*s.I];I2=multiplication(1,J);An=I2.nullspace().transpose();Mx=multiplication(1,[1,-1,0,k]);eq=Mx.matmul(An);C1=eq.transpose().nullspace();E,pp=C1.rref();print('PARAM_COLON',sign,E.to_Matrix(),flush=True);mm=eq.to_Matrix();minors=[s.factor(mm[list(ix),list(jx)].det()) for ix in __import__('itertools').combinations(range(mm.rows),3) for jx in __import__('itertools').combinations(range(mm.cols),3)];gg=s.factor(s.gcd_list([s.fraction(s.cancel(z))[0] for z in minors if z]));print('RANK_DROP_GCD',sign,gg,flush=True)
Path('work/2157_main10_parametric_colons.txt').write_text('See log for exact QQ(i)(k) row spaces.\n')
