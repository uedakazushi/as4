import sys,pickle,sympy as s
sys.path.insert(0,'code');units,images,es=pickle.load(open('work/cy0_248_Fzero_C3_support.pkl','rb'));basis=pickle.load(open('work/cy0_248_Fzero_C3_support_gb.pkl','rb'));lam,g=s.symbols('lam g');GG=s.groebner(basis,g,lam,order='grevlex',domain=s.QQ);print('BASIS',len(GG),'DIM0',GG.is_zero_dimensional,flush=True);factors=[]
for e in units+images:
 n,de=s.cancel(e).as_numer_denom()
 for f,k in s.factor_list(n)[1]:
  f=s.Poly(f,g,lam).monic().as_expr()
  if f not in factors:factors.append(f)
factors.sort(key=s.count_ops);rem=s.S.One
for i,f in enumerate(factors):
 rem=GG.reduce(s.expand(rem*f))[1];print('UNIT',i,'REMAINDER_OPS',s.count_ops(rem),flush=True)
 if rem==0:break
for exponent in [1,2,4,8,16,32,64,128]:
 if rem==0:print('UNIT_PRODUCT_NILPOTENT',exponent,flush=True);break
 rem=GG.reduce(s.expand(rem**2))[1];print('SQUARED',exponent*2,'OPS',s.count_ops(rem),flush=True)
else:print('NOT_NILPOTENT_WITHIN_BOUND',flush=True)
pickle.dump((basis,factors,exponent,rem),open('work/cy0_248_Fzero_C3_support_nil.pkl','wb'))
