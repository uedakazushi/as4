import sys,pickle,sympy as s
sys.path.insert(0,'code');values,units,es=pickle.load(open('work/cy0_248_Fzero_C3_finish.pkl','rb'));lam,g=s.symbols('lam g');print('RAW_GB_START',flush=True);GG=s.groebner(es,g,lam,order='grevlex',domain=s.QQ);print('RAW_GB_LENGTH',len(GG),'DIM0',GG.is_zero_dimensional,flush=True);pickle.dump(list(GG),open('work/cy0_248_Fzero_C3_rawgb.pkl','wb'));factors=[]
for e in units:
 n,de=s.cancel(e).as_numer_denom()
 for f,k in s.factor_list(n)[1]:
  f=s.Poly(f,g,lam).monic().as_expr()
  if f not in factors:factors.append(f)
rem=s.S.One
for f in factors:rem=GG.reduce(s.expand(rem*f))[1]
print('UNIT_PRODUCT_REMAINDER_OPS',s.count_ops(rem),flush=True)
for exponent in [1,2,4,8,16,32,64,128]:
 if rem==0:print('UNIT_PRODUCT_NILPOTENT',exponent,flush=True);break
 rem=GG.reduce(s.expand(rem**2))[1];print('SQUARED',exponent*2,'OPS',s.count_ops(rem),flush=True)
else:print('NOT_NILPOTENT_WITHIN_BOUND',flush=True)
pickle.dump((list(GG),factors,exponent,rem),open('work/cy0_248_Fzero_C3_unitnil.pkl','wb'))
