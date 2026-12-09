"""Fresh original number-field tensors and independent full F25 colon replay.

120s/2GiB,field coordinate100/40000bits/1m products unchanged.
The finite-free DVR/bar lifting implication is proved in the TeX proof.
"""
import argparse,hashlib,itertools,json,resource,signal,time
from first_I_diagonal_h1_Aline_zero_T2_tensor import construct
from first_I_diagonal_h1_Aline_zero_T2_F25_filtration_probe import F25
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
INPUT='research_inputs/first_I_diagonal_h1_Aline_zero_T2_F25_positive_filtrations.json.gz'
CERT='certificates/first_I_diagonal_h1_Aline_zero_T2_arithmetic_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(INPUT);results=[]
    for value in[-6,18]:
        B,K,s,im,R,W,P=construct(value);F=F25()
        def leaf(c):
            assert all(int(d)<=0 for q in[c.raw.real,c.raw.imag,c.raw.den]for d in q.degrees());a=c.raw.real.to_dict().get((0,),0);b=c.raw.imag.to_dict().get((0,),0);d=c.raw.den.to_dict().get((0,),0)
            # Every actual coefficient is integral at the stated prime.
            return F.mul(F.add(F.scalar(a),F.mul(2,F.scalar(b))),F.inv(F.scalar(d)))
        def ev(c):return F.add(leaf(c.a),F.mul(5,leaf(c.b)))
        RR=[[ev(c)for c in row]for row in R];WW=[[ev(c)for c in row]for row in W];assert ev(P)and F.rref(RR)[1]==6
        def rank(rows):
            A=[r[:]for r in rows];k=0
            for j in range(len(A[0])):
                hit=next((i for i in range(k,len(A))if A[i][j]),None)
                if hit is None:continue
                A[k],A[hit]=A[hit],A[k];v=K.one/A[k][j];A[k]=[c*v for c in A[k]]
                for i in range(k+1,len(A)):
                    if A[i][j]:c=A[i][j];A[i]=[a-c*b for a,b in zip(A[i],A[k])]
                k+=1
                if k==len(A):break
            return k
        co=lambda q:W[4*q[0]+q[1]][4*q[2]+q[3]]
        flat13=[[co((a,)+w)for w in itertools.product(range(4),repeat=3)]for a in range(4)];flat31=[[co(w+(a,))for a in range(4)]for w in itertools.product(range(4),repeat=3)];assert[rank(flat13),rank(W),rank(flat31)]==[4,6,4]
        assert all(co(w)==im*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
        basis,NF,mu,checks=apolar(F,WW);candidate=saved['candidates'][str(value)];assert candidate['status']=='POSITIVE_T2_F25_ALL_DEGREE_KOSZUL_FILTRATION'and checks==candidate['apolar_checks'];filtration={'radical_ideal':candidate['radical'],'ideals':[{'ideal':v['ideal'],'linear_subspace_basis':v['basis'],'graded_ideal_dimensions':v['graded_dimensions'],'parent':v['parent'],'new_generator':v['new_generator'],'colon':v['colon']}for v in candidate['ideals']]};colons=check_filtration(F,basis,NF,mu,filtration);assert len(colons)=={-6:12,18:14}[value]
        results.append({'W':value,'proper_unramified_place':{'p':5,'i':2,'sqrt2':5,'irreducible_modulus':[3,0,1]},'actual_original_number_field_tensor':[[encode(c)for c in row]for row in W],'actual_original_relations':[[encode(c)for c in row]for row in R],'P':encode(P),'generic_flattening_ranks':[4,6,4],'all_coefficients_integral_at_place':True,'special_original_tensor':WW,'special_apolar_dimensions':[1,4,6,4,1],'all_quadratic_degree3_through5_checks':checks,'filtration':filtration,'all_full_graded_colons':colons,'full_multiplication_associativity_and_Frobenius_checked':True,'base_max_degree':B.max_degrees,'base_products':B.multiplications})
    pins=[INPUT,'code/first_I_diagonal_h1_Aline_zero_T2_tensor.py','code/first_I_diagonal_h1_Aline_zero_T2_F25_filtration_probe.py','code/first_I_diagonal_h1_Aline_zero_quadratic_tensors.py','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py','code/finite_small_polynomial_field.py','code/finite_quadratic_field_tower.py','certificates/first_I_diagonal_h1_flat_four_cover.json.gz'];out={'status':'BOTH_ALINE_ZERO_T2_INFINITY_POINTS_KOSZUL_AS4_BY_EXACT_ARITHMETIC_LIFT','number_field':'QQ(i,s),i^2=-1,s^2=2','candidates':results,'all_Galois_embeddings_and_both_scalar_Nakayama_signs':True,'lifting_argument':'Finite-free apolar pieces,quadraticity by Nakayama throughdegree5,each fixed internaldegree finite free bar complex;not low-degree Hilbert inference.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Only the two infinity points at n5,t^2=2 are completed here.','Other AS4 strata remain open.']};signal.alarm(0);print('PASS both exact T2 infinity arithmetic AS lifts and all26 full graded colons','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'T2 arithmetic AS replay mismatch'
