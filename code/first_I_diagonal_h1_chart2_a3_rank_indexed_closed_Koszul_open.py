"""All closed h1 Koszul sufficiency on an explicit indexed norm open.

The finite matrices prove only that the exact norm polynomials are nonzero.
The all-degree conclusion uses actual identities and the scalar-Frobenius
nil-plane/two-pairing lemmas.600s/2GiB,120s stages,unchanged coordinate caps.
"""
import hashlib,itertools,json,signal,time
from first_I_diagonal_h1_chart2_small_two_pairings import run as pairings
from first_I_primitive_tower_rows import encode,leaves
from first_I_diagonal_tower_modular_norm import witness
from first_I_reflected_regular_points import ROOT


def stable(v):
    if isinstance(v,dict):return{k:stable(x)for k,x in v.items()if k!='seconds'}
    if isinstance(v,list):return[stable(x)for x in v]
    return v


def compute():
    start=time.monotonic();B,F,E,Q,up,um,R,W,rho,sample,point,source,P,data,qs,pairs,previous=pairings();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));zero,one=Q.zero,Q.one;total=lambda v:sum(v,zero);units=[];normrecords=[];matrices=[]
    def det(M):
        out=zero
        for pm in itertools.permutations(range(len(M))):
            v=one
            for i,j in enumerate(pm):v*=M[i][j]
            out+=(-1 if sum(pm[i]>pm[j]for i in range(len(M))for j in range(i+1,len(M)))%2 else 1)*v
        return out
    def finite(value):return[witness(B,F,E,Q,value,2,3,1009,i)for i in[469,540]]
    def unit(label,value,indices):
        ws=finite(value);assert all(x['determinant']for x in ws),('indexednormfinitezero',label);units.append(value);normrecords.append({'label':label,'indices':indices,'actual_tower_element':encode(value),'indexed_norm_definition':'det of multiplication by the displayed element on basis (1,kappa,eta,kappa*eta,xi,kappa*xi,eta*xi,kappa*eta*xi)','both_Gaussian_finite_witnesses':ws})
    def rank_minor(M,r,label):
        for rows in itertools.combinations(list(range(1,len(M)))+[0],r):
            for cols in itertools.combinations(list(range(1,len(M[0])))+[0],r):
                if not sample(det([[M[i][j]for j in cols]for i in rows])):continue
                value=det([[M[i][j]for j in cols]for i in rows]);ws=finite(value)
                if all(w['determinant']for w in ws):unit(label,value,{'rows':list(rows),'columns':list(cols)});return
        raise AssertionError(('no_declared_unit_minor',label))
    for name,(parent,eta,avec,ann),old in zip(['up','um'],data,previous['direct_nil_plane_cycle']['records']):
        right=[[total(R[k][4*a+b]*parent[b]for b in range(4))for a in[0,2,3]]for k in range(6)];left=[[total(R[k][4*b+a]*parent[b]for b in range(4))for a in[0,2,3]]for k in range(6)];assert all(not total(R[k][4*a+b]*parent[a]*parent[b]for a in range(4)for b in range(4))for k in range(6));ix=old['nil_minor_rows'];unit(name+'_right_nil_rank3_and_ann_basis',det([[right[i][j]for j in range(3)]for i in ix]),{'rows':ix,'columns':[0,2,3]});rank_minor(left,3,name+'_left_nil_rank3');unit(name+'_second_plane_independence',avec[3],{'coordinate':3})
        for tag,x in[('canonical',eta),('second',avec)]:
            N=[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
            if tag=='canonical':
                rows=old['second_colon_minor_rows'];cols=[0,2];unit(name+'_'+tag+'_quotient_rank2',det([[N[i][j]for j in cols]for i in rows]),{'rows':rows,'columns':cols,'selected_by':'the second-plane coordinate3 cofactor'})
            else:rank_minor(N,2,name+'_'+tag+'_quotient_rank2')
            matrices.append(N)
        print('INDEXED_CLOSED_KOSZUL_RANK_UNITS',name,len(units),'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    for name,A in zip(['up','um'],pairs):unit(name+'_perfect_pairing',det(A),{'rows':[0,1],'columns':[0,1]})
    assert len(units)==12
    poles={}
    def walk(value):
        if hasattr(value,'raw'):
            p=value.den;literal=[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
            if len(literal)>1 or literal[0][0]!=[0,0]:poles[json.dumps(literal,separators=(',',':'))]=literal
        elif hasattr(value,'a')and hasattr(value,'b'):walk(value.a);walk(value.b)
        elif isinstance(value,(list,tuple)):
            for c in value:walk(c)
    walk([F.square,E.square,Q.square,R,W,P,data,qs,pairs,matrices,units]);ordered=[poles[k]for k in sorted(poles)]
    # All coordinate poles are proper at the norm-witness base point.
    for literal in ordered:
        assert sum(int(__import__('flint').fmpq(c).numerator)*pow(int(__import__('flint').fmpq(c).denominator),-1,1009)*pow(2,m[0],1009)*pow(3,m[1],1009)for m,c in literal)%1009
    pins=['code/first_I_diagonal_bounded_gaussian.py','code/first_I_diagonal_h1_tower_tensor.py','code/first_I_diagonal_h1_point_plane_probe.py','code/first_I_diagonal_h1_Pf_normalized_relations.py','code/first_I_diagonal_h1_direct_nil_planes.py','code/first_I_diagonal_h1_two_pairings.py','code/first_I_primitive_tower_rows.py','code/first_I_diagonal_tower_modular_norm.py','research/proofs/FIRST_I_HI_UNIFORM_KOSZUL_OPEN.tex','research/proofs/FIRST_I_HI_PAIRING_CHART_KOSZUL_OPEN.tex','certificates/first_I_diagonal_h1_flat_four_cover.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz']
    report={'status':'ALL_CLOSED_DIAGONAL_H1_KOSZUL_AS4_ON_EXPLICIT_INDEXED_NORM_OPEN','fresh_original_tensor_and_direct_plane_pairing_identities':stable(previous),'canonical_generators':'vpm=(0,1,(-t+/-xi)/2,0);epm=(1,0,1-n,(t+/-xi)/2);xi^2=t^2-4','exact_tower_chart':'Aline=n+t^2-7;eta=2S+t;kappa=(W-2(n-2)S+c)/e;e=(n-3)(n+1)/(2Aline)','all_twelve_actual_unit_norms':normrecords,'all_regular_coordinate_denominator_polynomials':ordered,'regular_coordinate_denominator_count':len(ordered),'base_factor':'t*(n+1)*(n-3)*(n+t^2-7)*((t^2-4)*(n^2-6n+4t^2-7))*D109(n,t^2)','localization_definition':'base_factor times every displayed denominator times every indexed multiplication norm and its Gaussian conjugate !=0;NO expanded norm polynomial is claimed','nonempty_norm_open_proved_by_all_8dim_multiplication_determinants_at_n2_t3_mod1009_both_i':True,'finite_witness_is_not_used_as_all_degree_Koszul_proof':True,'all_closed_conclusion':'All four geometric h1 points are Koszul AS4 on this base open;both scalar Nakayama signs.The proof uses exact all-degree nil-plane and two-pairing lemmas.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'limits':['Only the h1 branch is covered by this new all-closed AS open.','Norm determinants are explicitly indexed and have nonzero finite witnesses;their expanded polynomial/factorization is not computed.','The complementary divisors,remaining marked roots,original exhaustion outside revision109 U,other forms and fullAS4 remainOPEN.']};print(report['status'],'seconds',time.monotonic()-start,'units',len(units),'poles',len(ordered),flush=True);signal.alarm(0);return report


if __name__=='__main__':
    start=time.monotonic()
    try:
        r=compute();(ROOT/'work/first_I_diagonal_h1_chart2_a3_rank_indexed_closed_Koszul_open_report.json').write_text(json.dumps(r,indent=2)+'\n')
    except Exception as e:(ROOT/'work/first_I_diagonal_h1_chart2_a3_rank_indexed_closed_Koszul_open_STOP.json').write_text(json.dumps({'status':'INDEXED_KOSZUL_OPEN_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
