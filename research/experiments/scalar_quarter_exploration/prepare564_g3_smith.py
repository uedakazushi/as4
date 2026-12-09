exec(open('code/verify_scalar_quarter_ten_weight_generic_frobenius.py').read().split("print('G3 BUILT'")[0])
# Clear only factors already invertible in the original domain.
E=(u*(1+4*u**4))**4
GG=G3.to_Matrix().applyfunc(lambda q:s.cancel(E*q))
for q in GG:s.Poly(q,u,domain=s.QQ_I)
def fmt(q):
 ts=[]
 for (ex,),co in s.Poly(q,u,domain=s.QQ_I).terms():ts.append('('+str(co).replace('I','j')+')'+('*u^'+str(ex)if ex else''))
 return'+'.join(ts).replace('+-','-')
cmd=['LIB "/workspace/as4-cas/root/usr/share/singular/LIB/jacobson.lib";','ring r=(0,j),(u),dp;','minpoly=j^2+1;','matrix M[40][24]='+','.join(fmt(q)for q in GG)+';','print("G3_SMITH_START");','list S=smith(M,1,1);','print("CHECK");print(S[1]*M*S[3]-S[2]);','for(int k=1;k<=24;k++){print("DIAGONAL "+string(k));print(string(S[2][k,k]));}','write("work/564_g3_U.txt",string(S[1]));','write("work/564_g3_D.txt",string(S[2]));','write("work/564_g3_V.txt",string(S[3]));','quit;'];Path('work/564_g3_smith.sing').write_text('\n'.join(cmd)+'\n')
