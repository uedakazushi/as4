#!/usr/bin/env python3
"""113 exact integer determinants determine a proved degree112 quotient.

No coefficient-height guess,no rational-function solve,no modular factor lift.
Three numerical worker processes,at most8 points/120s per batch,600s whole.
"""
import argparse,concurrent.futures,hashlib,itertools,json,os,resource,signal,struct,subprocess,time
from flint import fmpq,fmpq_poly,fmpz_poly,nmod_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_tau_line_explicit_exception_polynomial.json.gz'


def compute():
    begin=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_tau_line_explicit_exception_polynomial';work.mkdir(exist_ok=True)
    gcd=archive('certificates/first_I_tau_line_two_minor_gcd.json.gz');jets=archive('certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz');assert jets['Delta_degree_upper_bound']==572 and jets['four_bounded_column_traces']['infinity']['order_is_exact'];assert[jets[k]for k in['Delta_zero_order_lower_bound','Delta_two_order_lower_bound','Delta_four_order_lower_bound']]==[392,16,52]
    sources,targets,spec=source_data(work);indexed=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');assert spec['fresh_source_sha256']==indexed['fresh_universal_source_sha256'];mons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];path=work/'original.bin'
    with path.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,0,1665,3))
        for k,col in enumerate(sources+targets):
            out.write(struct.pack('<II',k,len(col)))
            for row,p in sorted(col.items()):
                terms=[(e,int(c))for e,c in enumerate(p.coeffs())if c];out.write(struct.pack('<QI',mons[row],len(terms)))
                for e,c in terms:s=str(c).encode();out.write(struct.pack('<II',e,len(s)));out.write(s)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
    def compile(label,source):
        binary=work/label;subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/source),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30);return binary
    prefix=compile('prefix','code/first_I_tau_line_determinant_prefix.cpp');batch=compile('batch','code/first_I_tau_line_integer_determinant_batch.cpp');pivots='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt';selection='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_selection.txt'
    with(work/'prefix.out').open('w')as log:r=subprocess.run([str(prefix),str(path),str(ROOT/pivots),str(ROOT/selection),str(work)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
    assert r.returncode==0,'bounded fresh determinant prefix stop';minor=work/'minor.txt';assert hashlib.sha256(minor.read_bytes()).hexdigest()==gcd['two_fresh_prefix_and_modular_determinant_records'][0]['all92416_minor_polynomial_cells_sha256']
    xs=[x for x in range(3,200)if x!=4][:113];assert len(xs)==len(set(xs))==113;chunks=[xs[j:j+8]for j in range(0,len(xs),8)]
    def evaluate(item):
        j,points=item;folder=work/('batch'+str(j));folder.mkdir(exist_ok=True);pp=folder/'points.txt';pp.write_text(str(len(points))+' '+' '.join(map(str,points))+'\n');dest=folder/'values.txt'
        with(folder/'native.out').open('w')as log:r=subprocess.run([str(batch),str(minor),str(pp),str(dest)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=125)
        assert r.returncode==0,('bounded integer determinant batch stop',j,r.returncode)
        records=[(int(line.split()[0]),int(line.split()[1]))for line in dest.read_text().splitlines()];assert[x for x,v in records]==points;return records
    values={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=3)as pool:
        pending=[pool.submit(evaluate,item)for item in enumerate(chunks)]
        for future in concurrent.futures.as_completed(pending):
            for x,v in future.result():assert x not in values;values[x]=v
            print('EXACT_INTEGER_DETERMINANT_POINTS',len(values),'of113 seconds',time.monotonic()-begin,flush=True)
    assert sorted(values)==xs;ys=[]
    for x in xs:
        divisor=x**513*(x-2)**16*(x-4)**52;assert divisor and values[x]%divisor==0,'known monic factors must divide each integer determinant';ys.append(values[x]//divisor)
    # Newton divided differences over QQ;the known degree bound is112.
    dd=list(map(fmpq,ys))
    for width in range(1,113):
        for j in range(112,width-1,-1):dd[j]=(dd[j]-dd[j-1])/(xs[j]-xs[j-width])
    T=fmpq_poly([0,1]);P=fmpq_poly([])
    for j in range(112,-1,-1):P=P*(T-xs[j])+dd[j]
    assert P.degree()==112 and all(c.denominator==1 for c in P.coeffs());Q=fmpz_poly([int(c)for c in P.coeffs()]);assert all(Q(x)==y for x,y in zip(xs,ys));assert(Q+1)(xs[0])!=ys[0]
    preliminary={'degree':112,'integer_quotient_coefficients':list(map(str,Q.coeffs())),'points':xs,'exact_integer_determinants':[str(values[x])for x in xs]};(work/'reconstructed_polynomial.json').write_text(json.dumps(preliminary,separators=(',',':'))+'\n')
    remaining=int(600-time.monotonic()+begin);assert remaining>0;signal.alarm(min(120,remaining));unit,factors=Q.factor();product=fmpz_poly([int(unit)])
    for q,m in factors:product*=q**m
    assert product==Q,'full integer factor product';signal.alarm(max(1,int(600-time.monotonic()+begin)))
    prime=gcd['prime'];h=nmod_poly(gcd['modular_gcd'],prime);factorrecords=[];kept=[]
    for q,m in factors:
        bar=nmod_poly(list(map(int,q.coeffs())),prime);assert bar.degree()==q.degree(),'factor leading coefficient must be a unit'
        known=any(q.degree()==1 and q(a)==0 for a in[0,2,4]);divides=not(h%bar)
        if not known and divides:kept.append(q)
        factorrecords.append({'primitive_integer_factor':list(map(str,q.coeffs())),'degree':q.degree(),'multiplicity':int(m),'excluded_known_coefficient':known,'full_reduction_divides_modular_gcd':divides,'retained_for_char0_common_support':not known and divides})
    H=fmpz_poly([1])
    for q in kept:H*=q
    bound=H.degree();assert 0<=bound<55,'explicit factor filter should improve the adopted55 bound'
    pins=['code/first_I_simple_xy_one_source.py','code/first_I_tau_line_determinant_prefix.cpp','code/exact_univariate_polynomial_module_rank.cpp','code/first_I_tau_line_integer_determinant_batch.cpp',pivots,selection,'certificates/first_I_xy_one_tau_line_minor.json.gz','certificates/first_I_tau_line_two_minor_gcd.json.gz','certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'EXACT_INTEGER_INTERPOLATION_AND_CHAR0_FACTOR_EXCEPTION_FILTER','scope':gcd['scope'],'fresh_original_source_sha256':spec['fresh_source_sha256'],'all113_exact_integer_determinants':preliminary,'integer_quotient_definition':'detR1/[tau^513*(tau-2)^16*(tau-4)^52];degree112 proved before interpolation','full_factorization_content':str(unit),'full_primitive_ZZ_factors':factorrecords,'explicit_remaining_exception_polynomial':list(map(str,H.coeffs())),'remaining_degree':bound,'all_exact_integer_factor_products':True,'actual_changed_interpolation_coefficient_rejected':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The integer polynomial is determined by113 exact evaluations and its previously proved degree112,not by guessed coefficient heights.','A retained factor is only a possible common factor;AS existence or necessity failure at its roots is not asserted.','No modular factor is lifted to QQ;actual QQ factors are reduced and excluded by a divisibility obstruction.','All remaining coefficient values,AS sufficiency,and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'factor_degrees',[q.degree()for q,m in factors],'remaining',bound,'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'explicit integer exception polynomial replay mismatch'
