"""The zero-cross slice and all parameter exchanges on nonopposite zero-self conics."""
import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_zero_self import form,generic_coefficients
from verify_scalar_minus_zero_rank_five_complement_rank_one import R,beta,gamma,native_tensor,t
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank

Z = sp.Symbol("Z")
K = FractionField([R,Z])
one,zero = K.one,K.zero
ratio,zeta = map(K.from_sympy,(R,Z))


def tensor(rr,zz,tt):
    vals = generic_coefficients(rr,zz,tt)
    return native_tensor(form,vals[beta],vals[gamma],rr,vals)


def exchanges():
    W = tensor(R,Z,t)
    replacements = [
        ([1,0,2,3],[-1,-1,-1,1],-1,(R,(R-1)**2/(Z*(R+1)**2),-t)),
        ([0,1,3,2],[R,-R,1,1],-R,(1/R,-Z,-t/R)),
    ]
    for permutation,scales,odd,params in replacements:
        target = tensor(*params)
        assert (exchange(W,permutation,scales,odd)-target).applyfunc(sp.factor).is_zero_matrix


def filtration_matrices(C,field,ratio,zeta,basis,z,other,extra,w1,w2):
    """Check the four colon inclusions and the two full-rank pure mixed tensors."""
    x,y,P,Q = basis
    zero = field.zero
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    matrices = []
    for pt,partner in [(x,x),(y,y),(z,other),(other,z)]:
        left = product_rows(C,pt)
        assert all(not dot(partner,c) for c in zip(*left))
        matrices.extend([left,product_rows(C,pt,False)])
    for v,w in planes:
        matrices.append(product_rows(C,v)+product_rows(C,w))
    for source,vt,pl in [(x,y,planes[2]),(y,w1,planes[1]),(z,extra,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(C,vt)
        assert rank(product_rows(C,source)+[[dot(v,col) for col in zip(*rows)] for v in pl],field)==3
    H,J = (ratio+1)*(ratio+1)*zeta,(ratio-1)*(ratio-1)
    den = ratio*ratio-1
    blocks = [[-H-J,-den*(zeta+1),-H+J,-den*(zeta-1)],
              [H-J,H+J,den*(zeta-1),den*(zeta+1)]]
    for idx,(positions,block) in enumerate(zip([(8,9,12,13),(2,3,6,7)],blocks)):
        vec, = nullspace(matrices[8+idx],field)
        native = [dot(row,vec) for row in C]
        target = [zero]*16
        for j,entry in zip(positions,block):
            target[j] = entry
        scale = native[positions[0]]/block[0]
        assert scale and all(v==scale*b for v,b in zip(native,target))
        assert block[0]*block[3]-block[1]*block[2]==(2*idx-1)*8*ratio*zeta*den
    return matrices


def test_filtration():
    W = tensor(R,Z,0)
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    C = sp.Matrix.hstack(*[(W[:,4*i+j]+W[:,4*j+i])/2 for i,j in pairs])
    C = [[K.from_sympy(sp.cancel(e)) for e in row] for row in C.tolist()]
    x,y,P,Q = [[one if i==j else zero for i in range(4)] for j in range(4)]
    z,other = [zero,zero,ratio,one],[zero,zero,-ratio,one]
    w1 = [(ratio-1)/2,zero,-one,one]
    w2 = [(ratio-1)/(2*(ratio+1)),-one/2,one,zero]
    matrices = filtration_matrices(C,K,ratio,zeta,(x,y,P,Q),z,other,P,w1,w2)
    def polynomial(poly):
        return sum((sp.Rational(int(c.numerator),int(c.denominator))*R**j*Z**k
                    for (j,k),c in poly.to_dict().items()),sp.S.Zero)
    def parts(value):
        return polynomial(value.n),polynomial(value.d)
    witnesses = ["123,012 123,013"]*2+["023,012 023,013"]*2
    witnesses += ["012,012 012,013 012,014 012,024"]*4
    witnesses += ["12346,01245 12346,01345","01234,01245 01234,01345 01235,01345",
                  "02345,01234","01267,01234"]
    for j,(M,indices) in enumerate(zip(matrices,witnesses)):
        check_rank(M,3 if j<8 else 5,indices,[R,R-1,R+1,Z],coefficients=K,
                   parts=parts,variables=(R,Z),domain=sp.QQ)


if __name__=="__main__":
    exchanges()
    test_filtration()
    print("PASS: every zero-cross coefficient is regular; the two exchanges act for all t")
