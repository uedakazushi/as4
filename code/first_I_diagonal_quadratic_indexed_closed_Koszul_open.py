"""All closed remaining diagonal branches on an indexed source-rank norm open.

600s/2GiB,120s stages,unchanged coordinate100/40000bit/1m products.
Actual3/5 source minors and2 pairings are represented by their rank24/40/16
multiplication matrices;no expanded large field determinant is claimed.
"""
import hashlib,itertools,json,signal,time
from flint import fmpq
from first_I_diagonal_quadratic_intrinsic_pairing_witnesses import run as pairings
from first_I_diagonal_bounded_gaussian import Element as BaseElement
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_mixed_quartic_finite_norm import Finite
from first_I_finite_module_norm_witnesses import witness
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def compute():
    start=time.monotonic();B,E,Q,h,t,S,U,n,ii,R,W,P,up,um,eu,em,a,amin,ann,annmin,canonical,ff,source,L,A,D,previous=pairings();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();zero,one=Q.zero,Q.one;total=lambda v:sum(v,zero);ffs=[ff,Finite(E,2,3,1009,540)];records=[];matrices=[]
    def enc(c):return[[encode(x)for x in c.a.values],[encode(x)for x in c.b.values]]
    def add(label,M,indices):
        ws=[witness(f,[[f.element(c)for c in row]for row in M])for f in ffs];assert all(w['determinant']for w in ws),('indexed_module_norm_zero',label);records.append({'label':label,'source_indices':indices,'actual_coefficient_algebra_matrix':[[enc(c)for c in row]for row in M],'indexed_norm':'det of the displayed matrix acting on the rank8 coefficient module in the mixed basis,then its Gaussian conjugate','module_rank':8*len(M),'both_Gaussian_finite_witnesses':ws});matrices.append(M)
    def select(M,rank,label,columnsets):
        values=[[[f.element(c)for c in row]for row in M]for f in ffs]
        for rows in itertools.combinations(range(len(M)),rank):
            for cols in columnsets:
                if all(witness(f,[[V[i][j]for j in cols]for i in rows])['determinant']for f,V in zip(ffs,values)):
                    add(label,[[M[i][j]for j in cols]for i in rows],{'rows':list(rows),'columns':list(cols)});return
        raise AssertionError(('no_declared_unit_source_minor',label))
    right=[[total(R[k][4*b+c]*up[c]for c in range(4))for b in[0,2,3]]for k in range(6)];left=[[total(R[k][4*c+b]*up[c]for c in range(4))for b in[0,2,3]]for k in range(6)];select(right,3,'right_nil_rank3',[(0,1,2)]);select(left,3,'left_nil_rank3',[(0,1,2)]);add('annihilator_basis_free_component',[[ann[0][3]]],{'free_coordinate':3});add('second_plane_independence',[[a[0]]],{'coordinate':0});print('REMAINING_CLOSED_NIL_NORMS',len(records),'seconds',time.monotonic()-start,flush=True)
    for tag,x in[('canonical',eu),('second',a)]:
        stage();extra=[[total(R[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)];M=[r+e for r,e in zip(right,extra)];cols=[(0,1,2,3+i,3+j)for i,j in itertools.combinations(range(4),2)];select(M,5,tag+'_original_ideal_rank5',cols);print('REMAINING_CLOSED_SOURCE5_NORM',tag,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    add('two_perfect_pairings_one_xi_norm',A,{'rows':[0,1],'columns':[0,1],'minus':'xi conjugate,so the same norm suffices'});assert len(records)==7
    # This exact identity also permits an independent eleven-ideal finite replay;
    # the pencil Koszul-family proof does not require a trace assumption.
    trace=-D[1][1]*A[0][0]+D[1][0]*A[1][0]+D[0][1]*A[0][1]-D[0][0]*A[1][1];assert not trace
    poles={}
    def addpole(lit):
        if len(lit)>1 or lit[0][0]!=[0,0]:poles[json.dumps(lit,separators=(',',':'))]=lit
    def walk(x):
        if hasattr(x,'raw'):addpole([[list(map(int,m)),str(c)]for m,c in sorted(x.den.to_dict().items())])
        elif hasattr(x,'values'):walk(x.values)
        elif hasattr(x,'a')and hasattr(x,'b'):walk(x.a);walk(x.b)
        elif isinstance(x,(list,tuple)):
            for a in x:walk(a)
        elif isinstance(x,dict):
            if all(k in x for k in['real','imag','den']):addpole(x['den'])
            else:
                for a in x.values():walk(a)
    walk([E.q,E.table,Q.square,R,W,P,a,ann,canonical,L,A,D,matrices,source,previous]);ordered=[poles[k]for k in sorted(poles)];nb=h+1+B.one/h;T=t*t;LG=nb+1-T;MG=(nb-1)**2-T;GG=-T*T+(2*nb*nb-6*nb+8)*T-9*nb*nb+30*nb-25;HG=T*T+(nb*nb-3*nb-8)*T+nb**3-9*nb*nb+15*nb+25;D109=(T-4)*LG*MG*GG*HG;basisdet=source['coefficient_algebra']['change_of_basis_determinant'];assert not basisdet['imag'];baseunits=[encode(h),encode(h-1),encode(h+1),encode(t),encode(T-4),encode(D109),basisdet]
    def evpoly(lit):return sum(int(fmpq(c).numerator)%1009*pow(int(fmpq(c).denominator)%1009,-1,1009)*pow(2,m[0],1009)*pow(3,m[1],1009)for m,c in lit)%1009
    for p in ordered:assert evpoly(p),'improper final coordinate pole at norm witness'
    for c in baseunits:assert not c['imag']and evpoly(c['real'])and evpoly(c['den']),'base unit fails proper finite witness'
    pins=['code/first_I_diagonal_quadratic_direct_kernel_witnesses.py','code/first_I_diagonal_quadratic_intrinsic_pairing_witnesses.py','code/first_I_diagonal_quadratic_monogenic_algebra.py','code/first_I_diagonal_quadratic_mixed_basis.py','code/first_I_diagonal_quadratic_mixed_tensor.py','code/first_I_quartic_scalar_Cramer_division.py','code/first_I_finite_module_norm_witnesses.py','code/first_I_mixed_quartic_finite_norm.py','code/first_I_monogenic_quartic_finite_norm.py','research_inputs/first_I_diagonal_quadratic_nil_plane_candidate_input.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','research/proofs/FIRST_I_HI_UNIFORM_KOSZUL_OPEN.tex','research/proofs/FIRST_I_HI_PAIRING_CHART_KOSZUL_OPEN.tex']
    r={'status':'ALL_CLOSED_REMAINING_DIAGONAL_MARKED_ROOTS_KOSZUL_AS4_ON_EXPLICIT_INDEXED_SOURCE_NORM_OPEN','original_cycle_and_pairing_witnesses':previous,'coefficient_atlas':source,'all_seven_indexed_actual_source_matrix_norms':records,'all_regular_final_coordinate_denominator_polynomials':ordered,'regular_coordinate_denominator_count':len(ordered),'base_unit_functions':baseunits,'open_definition':'Invert the displayed base unit functions and every final coordinate denominator,then all7 indexed module determinants and Gaussian conjugates.Nonempty at rational h2,t3.','geometric_cover':'The full length4 marked-root cover,not only an affine subset,on the displayed coefficient atlas.','all_closed_AS_sufficiency':'Every geometric point in this full marked-root fiber is Koszul AS4,on both scalar Nakayama signs.','hyperplane_proof':'Two perfect-pairing P1 pencils give a Koszul family with a homological-degree/generator-number induction;no finite orbit assumption.','extra_exact_trace_zero_for_independent_eleven_ideal_replay':True,'module_norm_sizes':[q['module_rank']for q in records],'norms_are_indexed_not_expanded_polynomials':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'limits':['The source norms are explicitly indexed determinants with all finite witness entries,not claimed expanded or factored.','The complement,other forms and fullAS4remainOPEN;this file alone has not yet integrated reflection descent and the original-coverage open.']};signal.alarm(0);print(r['status'],'seconds',time.monotonic()-start,'poles',len(ordered),'sizes',r['module_norm_sizes'],flush=True);return r


if __name__=='__main__':
    start=time.monotonic()
    try:
        r=compute();(ROOT/'work/first_I_diagonal_quadratic_indexed_closed_Koszul_open_report.json').write_text(json.dumps(r,indent=2)+'\n')
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_indexed_closed_Koszul_open_STOP.json').write_text(json.dumps({'status':'REMAINING_INDEXED_AS_OPEN_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
