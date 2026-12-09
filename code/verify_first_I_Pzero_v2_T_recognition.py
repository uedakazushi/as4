#!/usr/bin/env python3
"""All-parameter original v2 top is a fixed AS algebraT,not a new family.
Exact original tensor,PBW4 ambiguities,flattenings and actual generator map.
"""
import argparse,hashlib,itertools,json,time
from functools import lru_cache
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_pencil_boundary_field import Field
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_Pzero_v2_T_recognition.json.gz'
SOURCE='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'


def compute():
    start=time.monotonic();F=Field({'field_polynomial':[1,0,1],'tau_numerator':[0],'tau_denominator':[1]});O,Z,I=F.one,F.zero,F.k;raw=archive(SOURCE);qc=fmpq_mpoly_ctx.get(('x','y','t'));Phi=[[Z for b in range(12)]for a in range(12)]
    for(a,b),row in zip(itertools.combinations(range(12),2),raw['global_kernel_numerator']):
        c=fmpq_mpoly(row[2],qc);assert all(e==(0,0,0)for e in c.to_dict());Phi[a][b]=fmpq_poly([c.to_dict().get((0,0,0),0)]);Phi[b][a]=-Phi[a][b]
    assert all(not Phi[5][j]and not Phi[j][5]for j in range(12)),'the entire x,y,t-bearing frame row is unused'
    frame=[[Z for j in range(16)]for a in range(12)];half=fmpq_poly([fmpq(1,2)])
    specs=[[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)]]
    for a,row in enumerate(specs):
        for b,c in row:frame[a][b]=c
    for a,(u,v)in enumerate(itertools.combinations(range(4),2),6):frame[a][4*u+v]=I;frame[a][4*v+u]=-I
    W=[[sum((F.mul(frame[u][a],F.mul(Phi[u][v],frame[v][b]))for u in range(12)for v in range(12)if frame[u][a]and Phi[u][v]and frame[v][b]),Z)%F.G for b in range(16)]for a in range(16)]
    tensor={tuple(w):W[4*w[0]+w[1]][4*w[2]+w[3]]for w in itertools.product(range(4),repeat=4)};tensor={w:c for w,c in tensor.items()if c};rot={w[-1:]+w[:-1]:c for w,c in tensor.items()};eigen=next((q for q in[I,-I]if all(rot.get(w,Z)==F.mul(q,c)for w,c in tensor.items())),None);assert eigen is not None
    def add(a,b):
        out=dict(a)
        for w,c in b.items():
            v=(out.get(w,Z)+c)%F.G
            if v:out[w]=v
            else:out.pop(w,None)
        return out
    rules={(1,0):{(0,1):-O},(1,2):{(2,1):O,(3,0):2*O},(1,3):{(3,1):I,(0,0):O-I},(0,2):{(2,0):-I,(3,3):O+I},(0,3):{(3,0):-O},(2,3):{(3,2):-O}};order={3:0,2:1,0:2,1:3}
    for head,row in rules.items():
        for word in row:assert tuple(order[a]for a in word)<tuple(order[a]for a in head)
    @lru_cache(None)
    def normalword(word):
        at=next((j for j in range(len(word)-1)if word[j:j+2]in rules),None)
        if at is None:return {word:O}
        out={}
        for tail,c in rules[word[at:at+2]].items():
            for w,b in normalword(word[:at]+tail+word[at+2:]).items():out=add(out,{w:F.mul(c,b)})
        return out
    def normal(poly):
        out={}
        for w,c in poly.items():
            for mon,b in normalword(w).items():out=add(out,{mon:F.mul(c,b)})
        return out
    overlaps=[]
    for w in itertools.product(range(4),repeat=3):
        if w[:2]in rules and w[1:]in rules:
            left=normal({tail+w[2:]:c for tail,c in rules[w[:2]].items()});right=normal({w[:1]+tail:c for tail,c in rules[w[1:]].items()});assert left==right;overlaps.append(list(w))
    assert len(overlaps)==4
    for row in W:assert not normal({(j//4,j%4):c for j,c in enumerate(row)if c})
    def rank(M):
        n,m=len(M),len(M[0]);B=fmpq_mat(2*n,2*m)
        for a,row in enumerate(M):
            for b,c in enumerate(row):B[2*a,2*b]=c[0];B[2*a,2*b+1]=-c[1];B[2*a+1,2*b]=c[1];B[2*a+1,2*b+1]=c[0]
        r=B.rank();assert not r%2;return r//2
    flat13=[[tensor.get((a,)+w,Z)for w in itertools.product(range(4),repeat=3)]for a in range(4)];flat31=[[tensor.get(w+(a,),Z)for a in range(4)]for w in itertools.product(range(4),repeat=3)];ranks=[rank(flat13),rank(W),rank(flat31)];assert ranks==[4,6,4]
    def p(row):return {w:c for w,c in row if c}
    T=[p([((1,0),O),((0,1),O)]),p([((3,0),O),((0,3),O)]),p([((3,1),O),((1,3),-I),((0,0),O-I)]),p([((2,0),O),((0,2),-I),((1,1),O-I)]),p([((2,1),O),((1,2),O)]),p([((2,3),O),((3,2),-O),((0,1),-2*O)])]
    images=[(0,I),(3,O),(2,I),(1,O)]
    def image(rel,im):
        out={}
        for(a,b),c in rel.items():u,aa=im[a];v,bb=im[b];out=add(out,{(u,v):F.mul(c,F.mul(aa,bb))})
        return out
    assert all(not normal(image(rel,images))for rel in T);wrong=images[:];wrong[0]=(0,O);assert any(normal(image(rel,wrong))for rel in T)
    assert rank(Phi)==6 and rank([row[:6]for row in Phi[:6]])==4 and rank(Phi[:6])==5
    # The actual support and q0234 are independent of all projection parameters.
    def pf(M):
        if not M:return O
        return sum(((-1)**(j+1)*F.mul(M[0][j],pf([[M[a][b]for b in range(1,len(M))if b!=j]for a in range(1,len(M))if a!=j]))for j in range(1,len(M))),Z)%F.G
    def sub(ids):return [[Phi[a][b]for b in ids]for a in ids]
    assert not pf(sub(list(range(6))));assert pf(sub([0,2,3,4]))==half;assert pf(sub([0,1,2,3,4,8]))==fmpq_poly([fmpq(1,4)])
    pins=[SOURCE,'research/proofs/SCALAR_QUARTER_LINE_RANKTWO_BINARY_COMPLETE.tex','certificates/scalar_quarter_line_ranktwo_binary_complete_certificate.json']
    result={'status':'ORIGINAL_PZERO_V2_ALL_PARAMETER_TENSOR_IS_KNOWN_FIXED_AS_T','tensor_nonzero_coefficients':[[list(w),F.encode(c)]for w,c in sorted(tensor.items())],'all_parameter_independence_exact':True,'right_cyclic_eigenvalue':F.encode(eigen),'Nakayama_scalar_from_convention':F.encode(-F.inv(eigen)),'all_four_PBW_overlaps_exact':overlaps,'PBW_order_small_to_large':['d','c','a','b'],'all_source_relation_rows_in_PBW_space':True,'flattening_ranks':ranks,'original_Phi_rank':6,'selected_U_rank':4,'actual_symmetric_relation_projection_rank':5,'actual_commutator_dimension':1,'selected_P':0,'alternate_q0234':'1/2','alternate_P012348':'1/4','T_to_original_generators':['i*a','d','i*c','b'],'actual_changed_generator_map_rejected':True,'known_full_Aut':'Gm^2 semidirect C2,transported from the cited T theorem','no_nontrivial_unipotent_Aut':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This recognizes one global Pzero component,not every Pzero coefficient vector.','Known T classification and fullAut retain their written proofs and audit states;new PBW/tensor/isomorphism calculations are exact.','Unmarked AS isomorphism is asserted;projection parameters merely mark this same fixed algebra.']}
    print(result['status'],'cyclic',F.encode(eigen),'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'original Pzero v2/T recognition replay mismatch'
