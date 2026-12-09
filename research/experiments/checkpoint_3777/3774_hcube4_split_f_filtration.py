from pathlib import Path
s=Path('work/3773_hcube4_closed_filtration.py').read_text();s=s.replace("exec(compile(s,'h4_point_filtration_functions','exec'))", "s=s.replace('CM=[[NativeQuadraticFraction(F,c.a,-c.b)for c in row]for row in C]','CM=Cminus')\nexec(compile(s,'h4_point_filtration_functions','exec'))")
s=s.replace("exec(compile(b,'h4_actual_closed_model','exec'))", """b=b.replace('F=NativeQuadraticFunctionField(BA,gamma);fv=F.generator','F=NativeQuadraticFunctionField(BA,K.one)')
b=b.replace(' def lift(c):return NativeQuadraticFraction(F,c,K.zero)',' def lift(c):return NativeQuadraticFraction(F,c,K.zero)\\n from sympy.polys.rings import ring\\n PR,zz=ring(\"zz\",K);fac=(zz**2-PR(gamma)).factor_list()[1];assert len(fac)==2 and all(q.degree()==1 for q,m in fac);root=-fac[0][0].to_dict().get((0,),K.zero)/fac[0][0].to_dict()[(1,)];assert root*root==gamma;fv=lift(root)')
needle=' @functools.lru_cache(None)'
extra=''' Vminus=[lift(evh(row[0])*sv+evh(row[2])*rv)-lift(evh(row[1]))*fv for row in lin['V']];Cminus=[[F.zero]*12 for _ in range(12)]
 for row,(i,j)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):
  co=F.zero
  for p,v in zip(row,Vminus):
   val=sum((K.convert(S.Rational(str(c)))*xx**int(m[0])for m,c in fmpq_mpoly(p,pc).to_dict().items()if not m[1]and not m[2]),K.zero);co+=lift(val)*v
  Cminus[i][j]=co;Cminus[j][i]=-co
'''
b=b.replace(needle,extra+needle)
exec(compile(b,'h4_actual_split_f_closed_model','exec'))""")
s=s.replace('work/3773_hcube4_closed_filtration.json','work/3774_hcube4_split_f_filtration.json')
exec(compile(s,'h4_split_f_prepare','exec'))
