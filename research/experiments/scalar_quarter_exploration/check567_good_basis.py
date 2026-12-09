exec(open('code/verify_scalar_quarter_ten_weight_generic_frobenius.py').read().split("print('G3 BUILT'")[0])
rs=[22,23,4,8];print('GOOD_BASIS_MINOR',s.factor(K.to_sympy(M3.extract(rs,list(range(4))).det())),flush=True)
