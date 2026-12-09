"""Global low-open apolar bases from the invertible symmetric pairing.

All original quotient maps and representative identities are checked. The
caller proves source coefficients and the displayed Pfaffian are units.
"""
import sympy as s

def build_symmetric_apolar_basis(w,K,odd_scale_squared=None,PfSS_over_odd_scale=None):
    assert len(w)==256
    pairs=[(0,1),(0,2),(1,2),(0,3),(1,3),(2,3)];Q=[{4*a+b:K.one,4*b+a:K.one}for a,b in pairs];B=[[sum((ca*cb*w[16*a+b]for a,ca in row.items()for b,cb in col.items()),K.zero)for col in Q]for row in Q]
    assert all(not(B[j][k]+B[k][j])for j in range(6)for k in range(6))
    def pf(indices):
     if not indices:return K.one
     return sum(((-1 if j%2==0 else 1)*B[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),K.zero)
    pf6=pf(list(range(6)));assert pf6;AI=[[K.zero for _ in range(6)]for _ in range(6)]
    for j in range(6):
     for k in range(j+1,6):AI[j][k]=(-1 if(j+k)%2 else 1)*pf([a for a in range(6)if a not in(j,k)])/pf6;AI[k][j]=-AI[j][k]
    assert all(not(sum((B[j][a]*AI[a][k]for a in range(6)),K.zero)-int(j==k))for j in range(6)for k in range(6))
    C2=[[sum((w[16*word+b]*co*AI[a][k]for a,row in enumerate(Q)for b,co in row.items()),K.zero)for k in range(6)]for word in range(16)]
    assert all(not(sum((co*C2[word][k]for word,co in row.items()),K.zero)-int(j==k))for j,row in enumerate(Q)for k in range(6))
    flat2=[[w[16*word+tail]for tail in range(16)]for word in range(16)];eval2=[[sum((co*flat2[word][tail]for word,co in row.items()),K.zero)for tail in range(16)]for row in Q]
    assert all(not(sum((C2[word][a]*eval2[a][tail]for a in range(6)),K.zero)-flat2[word][tail])for word in range(16)for tail in range(16))
    for word in(0,5,10):assert all(not co for co in C2[word])
    assert all(not C2[15][k]for k in(3,4,5))
    C3=[[w[64*x+word]for x in range(4)]for word in range(64)];H=[]
    for k,y in[(3,3),(4,3),(5,3),(3,0)]:
     row={}
     for a,quadratic in enumerate(Q):
      for word,co in quadratic.items():
       left=16*y+word;right=4*word+y;row[left]=row.get(left,K.zero)+AI[a][k]*co;row[right]=row.get(right,K.zero)-K.from_sympy(s.I)*AI[a][k]*co
     row={word:co for word,co in row.items()if co};H.append(row)
    assert all(not(sum((co*C3[word][x]for word,co in row.items()),K.zero)-int(j==x))for j,row in enumerate(H)for x in range(4))
    eval3=[[sum((co*w[4*word+x]for word,co in row.items()),K.zero)for x in range(4)]for row in H]
    assert all(not(sum((C3[word][a]*eval3[a][x]for a in range(4)),K.zero)-w[4*word+x])for word in range(64)for x in range(4))
    assert not(sum((co*w[word]for word,co in H[0].items()),K.zero)-K.one)
    if odd_scale_squared is not None:
     assert PfSS_over_odd_scale is not None and pf6*odd_scale_squared==PfSS_over_odd_scale
    return {'coordinates':{1:[[K(int(i==j))for j in range(4)]for i in range(4)],2:C2,3:C3,4:[[co]for co in w]},'representatives':{1:[{j:K.one}for j in range(4)],2:Q,3:H,4:[H[0]]},'symmetric_pairing_matrix':B,'symmetric_pairing_inverse':AI,'symmetric_pairing_Pfaffian':pf6}
