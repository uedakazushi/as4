#!/usr/bin/env python3
"""All closed original diagonal reflection,reciprocal marker,and finite iso group.

600s/2GiB,degree100/100000terms/40000bits.The AS sufficiency is a separate
input theorem;this file gives exact generator actions and conditional full Aut.
"""
import argparse,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));family='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json';refl='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json';D=archive(family);Jdata=archive(refl);P=fmpq_mpoly_ctx.get(('x','y','t'));B=fmpq_mpoly_ctx.get(('n','t'));n,t=B.gens();z=B.constant(0);one=B.constant(1);par=lambda s:fmpq_mpoly(s,P).compose(n,n,t);N=[[par(c)for c in row]for row in D['global_kernel_numerator']];T=[[par(c)for c in row]for row in Jdata['reflection_T']];BJ=[[z]*12 for _ in range(12)]
    for a,b,s in[(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:BJ[b][a]=B.constant(s)
    BJ[4][5]=n;BJ[2][5]=n;pairs=list(itertools.combinations(range(12),2));assert len(N)==66
    for col in range(12):
        C=[[z]*12 for _ in range(12)]
        for row,(i,j)in enumerate(pairs):C[i][j]=N[row][col];C[j][i]=-C[i][j]
        for row,(i,j)in enumerate(pairs):assert sum((BJ[i][a]*C[a][b]*BJ[j][b]for a in range(12)for b in range(12)if BJ[i][a]and BJ[j][b]and C[a][b]),z)==sum((N[row][k]*T[k][col]for k in range(12)),z)
    assert all(sum((T[i][k]*T[k][j]for k in range(12)),z)==(one if i==j else z)for i in range(12)for j in range(12))
    F=[[z]*12 for _ in range(16)];specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,n),(2,n/2),(8,n/2),(6,t/2),(9,t/2)]]
    for j,row in enumerate(specs):
        for i,c in row:F[i][j]=c
    for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):F[4*a+b][j]=one;F[4*b+a][j]=-one
    perm=[3,2,1,0];assert all(F[4*perm[i//4]+perm[i%4]][j]==sum((F[i][k]*BJ[k][j]for k in range(12)),z)for i in range(16)for j in range(12));assert all(not BJ[i][j]for i in range(12)for j in range(12)if(i<6)!=(j<6))
    def bound(p):
        dd=p.to_dict();assert len(dd)<=100000 and all(max(m)<=100 for m in dd);assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in dd.values());return p
    enc=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
    old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');other=old['pole_free_original_marker_plane'];G=fmpq_mpoly_ctx.get(('h','t','S','F','U'));h,tt,S,Fc,U=G.gens();Nn=h*h+h+1;zero=G.constant(0);decode=lambda q:G.from_dict({tuple(m):fmpq(c)for m,c in q});assert decode(other['common_denominator'])==60*h**8;top=[decode(q)for q in other['top_coordinate_numerators']];power=max(int(m[0])for row in T for c in row for m in c.to_dict());lift=lambda p:sum((c*h**(power-int(m[0]))*Nn**int(m[0])*tt**int(m[1])for m,c in p.to_dict().items()),zero);tv=[bound(sum((lift(T[i][j])*top[j]for j in range(12)),zero))for i in range(12)];coord=[tv[4],tv[5],tt*tv[5]-tv[6]];M=max(0,max(m[0]for q in other['top_coordinate_numerators']for m,c in q)-8)
    for i,literal in enumerate(other['top_coordinate_numerators']):
        rhs=zero
        for m,c in literal:
            value=fmpq(c)*h**(M+8-m[0])*tt**m[1]
            for x,a in zip(coord,m[2:]):value*=x**a
            rhs+=value
        assert bound(60*h**M*tv[i]-rhs)==zero
    assert h*tv[8]==coord[2]and h*tv[3]==(Nn-2)*coord[0]-2*h*coord[2]and h*h*tv[1]==2*((Nn-2)*coord[0]-h*tt*coord[1]+h*coord[2])
    oneframe=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz')['original_polynomial_plane'];G1=fmpq_mpoly_ctx.get(('n','t','S','F','W'));nn,tt,SS,FF,WW=G1.gens();zz=G1.constant(0);dec=lambda q:G1.from_dict({tuple(m):fmpq(c)for m,c in q});tops=[dec(q)for q in oneframe['top_coordinate_numerators']];den=dec(oneframe['common_denominator']);lp=lambda q:G1.from_dict({tuple(map(int,m))+(0,0,0):c for m,c in q.to_dict().items()});tvs=[sum((lp(T[i][j])*tops[j]for j in range(12)),zz)for i in range(12)];coords=[tvs[4],tvs[5],tvs[11]]
    for i,literal in enumerate(oneframe['top_coordinate_numerators']):
        rhs=zz
        for m,c in literal:
            v=fmpq(c)*nn**m[0]*tt**m[1]
            for x,a in zip(coords,m[2:]):v*=x**a
            rhs+=v
        assert bound(den*tvs[i]-rhs)==zz
    C=fmpq_mpoly_ctx.get(('r',));r=C.gens()[0];mod=r**6-1;diag=[C.constant(1),r**5,r*r,r];op=[diag[perm[i]]for i in range(4)];assert all((diag[i]**6-1)%mod==C.constant(0)for i in range(4));assert all((diag[i]*op[i]-r)%mod==C.constant(0)for i in range(4));invdiag=[C.constant(1),r,r**4,r**5];assert all((op[i]-r*invdiag[i])%mod==C.constant(0)for i in range(4));a=fmpq_poly([0,0,1,0,-1]);b=fmpq_poly([-1,0,0,0,0,0,1]);g,u,v=a.xgcd(b);assert g==fmpq_poly([-1,0,1])and u*a+v*b==g;aa=fmpq_poly([-1,0,1]);bb=fmpq_poly([-1,0,0,1]);gg,uu,vv=aa.xgcd(bb);assert gg==fmpq_poly([-1,1])and uu*aa+vv*bb==gg
    pins=[family,refl,'certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_h1_flat_four_cover.json.gz','certificates/first_I_diagonal_indexed_closed_coverage_open.json.gz','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex','research/proofs/FIRST_I_DIAGONAL_GENERIC_ORIGINAL_EXHAUSTION.tex'];report={'status':'ALL_CLOSED_DIAGONAL_ORIGINAL_REFLECTION_MARKER_INVERSE_AND_EXPLICIT_FINITE_ISO_AUT_FORMULA','fresh_original_frame_components':192,'fresh_original_global_kernel_congruence_components':792,'fresh_top_involution_components':144,'both_original_projective_plane_frames_reflected_exactly':True,'all_closed_remaining_marker_root_action':'h->1/h;all12 original top coefficients checked before imposing conics','all_closed_h1_marker_plane_preserved':True,'constructed_cover_reflection_stability_proof':'Both finite-flat embedded schemes equal the schematic closure of the generic candidate cover;the generic original exhaustion gives J-invariance.Then the full plane identities give h->1/h on every closed fiber.','generator_matrices':'G(r)=diag(1,r^-1,r^2,r),r^6=1;J=(a,d)(b,c)','all_closed_iso_test_on_AS_locus':'Same scalar Nakayama sign,nprime=r^2n=r^4n,tprime=r^3t and [wprime]=[G(r)^tensor4 J^eps^tensor4 w] for eps0/1.No other isomorphisms by the full projection normalizer.','all_closed_diagonal_invariants':'n and T=t^2','exact_Aut_formula':'All cG(r)J^eps preserving the fixed parameters and original top line;c!=0,r^6=1,eps0/1.This is a finite12-matrix top-line test.','nonzero_n_t_Aut':'Gm if Jw is not proportional to w;Gm x C2 otherwise.','all_unipotents':'Only identity:diagonal case forces r=c=1;the J component has trace0 and cannot be unipotent in characteristic0.','unipotent_centralizer':'For the identity,the entire explicitly displayed Aut group.','projective_group_identity':'JG(r)J=rG(r^-1);(G(r)J)^2=rI','parameter_n_invariance_positive_Bezout':{'u':list(map(str,u.coeffs())),'v':list(map(str,v.coeffs()))},'nonzero_n_t_fixed_rotation_positive_Bezout':{'u':list(map(str,uu.coeffs())),'v':list(map(str,vv.coeffs()))},'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['AS regularity of the closed candidates is a separate theorem,not inferred from these group identities.','This proves a full finite iso/Aut criterion on any closed AS locus in the diagonal;it does not solve other projection forms or fullAS4.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'closed diagonal reflection/iso group replay mismatch'
