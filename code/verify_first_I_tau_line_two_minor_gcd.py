#!/usr/bin/env python3
"""Characteristic-zero common-support bound via two original minors.

The modular gcd gives a rigorous degree upper bound only because the first
integer polynomial retains its proved exact degree modulo the prime.
Original sources and both determinant multiplier logs are rebuilt exactly.
"""
import argparse,hashlib,itertools,json,os,resource,signal,struct,subprocess,time
from flint import nmod_poly
from first_I_reflected_regular_points import ROOT,archive
from verify_first_I_tau_line_degree_bounds import check_assignment
from first_I_simple_xy_one_source import source_data
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_tau_line_two_minor_gcd.json.gz'
ALT='research_inputs/first_I_tau_line_alternate_rows_selection.txt'
LEGACY='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_selection.txt'
PIVOTS='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt'


def compute(generate=False):
    begin=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_tau_line_two_minor_gcd';work.mkdir(exist_ok=True);old={}if generate else archive(CERT)
    indexed=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');jets=archive('certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz');assert jets['four_bounded_column_traces']['infinity']['order_is_exact']and jets['Delta_degree_upper_bound']==572
    legacy=list(map(int,(ROOT/LEGACY).read_text().split()));alt=list(map(int,(ROOT/ALT).read_text().split()));assert legacy[:309]==alt[:309]and len(alt)==613 and len(set(alt[309:]))==304
    prefix=list(map(int,(ROOT/PIVOTS).read_text().split()));prefixrows=prefix[3::2];rows2=prefixrows+alt[309:];assert len(set(rows2))==1132;keys=indexed['original_source_columns'];assert keys==prefix[2::2]+legacy[3:307]
    sources,targets,spec=source_data(work);assert spec['fresh_source_sha256']==indexed['fresh_universal_source_sha256'];mons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(mons)}
    source=work/'original.bin'
    with source.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,0,1665,3))
        for key,col in enumerate(sources+targets):
            out.write(struct.pack('<II',key,len(col)))
            for row,p in sorted(col.items()):
                terms=[(e,int(c))for e,c in enumerate(p.coeffs())if c];out.write(struct.pack('<QI',mons[row],len(terms)))
                for e,c in terms:s=str(c).encode();out.write(struct.pack('<II',e,len(s)));out.write(s)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
    def compile(name,path,flint=True):
        cmd=['g++','-O2','-std=c++17']+(['-I/tmp/as4-singular/usr/include']if flint else[])+[str(ROOT/path)]+([lib,'-lgmp']if flint else[])+['-o',str(work/name)];subprocess.run(cmd,env=env,check=True,timeout=30);return work/name
    native=compile('prefix','code/first_I_tau_line_determinant_prefix.cpp');detnative=compile('det','code/first_I_tau_line_modular_minor.cpp');prime=998244353;modular=[];prefixrecords=[]
    for label,selection in[('first',LEGACY),('second',ALT)]:
        dest=work/label;dest.mkdir(exist_ok=True)
        with(dest/'prefix.out').open('w')as log:r=subprocess.run([str(native),str(source),str(ROOT/PIVOTS),str(ROOT/selection),str(dest)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
        assert r.returncode==0,('bounded determinant prefix stop',label,r.returncode)
        exponent=0;factorlog=(dest/'determinant_factors.txt').read_text()
        for line in factorlog.splitlines():
            vals=list(map(int,line.split()));power,length,*coeff=vals;assert length==len(coeff)and coeff[-1]==1 and all(c==0 for c in coeff[:-1]),'nonmonomial determinant ratio is not covered';exponent+=power*(length-1)
        assert exponent==-121,'exact determinant ratio must be tau^-121 up to QQ unit'
        with(dest/'det.out').open('w')as log:r=subprocess.run([str(detnative),str(dest/'minor.txt'),str(dest/'det.txt'),str(prime)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=125)
        assert r.returncode==0,('bounded finite-field determinant stop',label,r.returncode)
        vals=list(map(int,(dest/'det.txt').read_text().split()));assert vals[0]==len(vals)-1;f=nmod_poly(vals[1:],prime);assert f and all(not f[e]for e in range(121));f=nmod_poly(list(map(int,f.coeffs()))[121:],prime);modular.append(f)
        prefixrecords.append({'label':label,'selection_sha256':hashlib.sha256((ROOT/selection).read_bytes()).hexdigest(),'fresh_source_binary_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'all92416_minor_polynomial_cells_sha256':hashlib.sha256((dest/'minor.txt').read_bytes()).hexdigest(),'exact_determinant_factor_log':factorlog,'ratio_tau_power':exponent,'normalized_integer_polynomial_mod_prime':list(map(int,f.coeffs())),'degree_mod_prime':f.degree()});print('FRESH_ORIGINAL_MINOR',label,'moddegree',f.degree(),'seconds',time.monotonic()-begin,flush=True)
    assert modular[0].degree()==572,'first degree must be preserved;otherwise no char0 gcd degree bound'
    h,s,t=modular[0].xgcd(modular[1]);assert s*modular[0]+t*modular[1]==h and not(modular[0]%h)and not(modular[1]%h);gcddegree=h.degree();assert gcddegree==505
    bad=h+nmod_poly([1],prime);assert modular[0]%bad or modular[1]%bad,'altered actual gcd accepted'
    ri={where[m]:i for i,m in enumerate(rows2)};columns=[{ri[r]:p for r,p in sources[k].items()if r in ri}for k in keys];n=1132;degrees=[max(p.degree()for p in col.values())for col in columns];cells=[(i,j,next(e for e,c in enumerate(p.coeffs())if c),p.degree())for j,col in enumerate(columns)for i,p in col.items()]
    if generate:
        assignment=compile('assignment','code/first_I_tau_line_assignment.cpp',False);path=work/'assignment.txt'
        with path.open('w')as f:
            f.write(f'{n} {len(cells)}\n')
            for cell in cells:f.write(' '.join(map(str,cell))+'\n')
        with(work/'assignment.out').open('w')as log:subprocess.run([str(assignment),str(path),str(work/'assignment_result.txt')],stdout=log,stderr=subprocess.STDOUT,env=env,check=True,timeout=125)
        data=list(map(int,(work/'assignment_result.txt').read_text().split()));pos=0;w=[]
        for mode in range(2):
            assert data[pos:pos+2]==[mode,n];cost=data[pos+2];pos+=3;table=data[pos:pos+3*n];pos+=3*n;w.append({'cost':cost,'matching':table[0::3],'row_dual':table[1::3],'column_dual':table[2::3]})
        assert pos==len(data)
    else:w=old['second_minor_assignment_witnesses']
    zero2,_=check_assignment(w,cells,degrees);ranknative=compile('rank','code/first_I_tau_line_integer_leading_rank.cpp');rankreports={}
    for value in[2,4]:
        M=[(i,j,int(p(value)))for j,col in enumerate(columns)for i,p in col.items()if p(value)];path=work/('tau'+str(value)+'.txt');report=path.with_suffix('.json')
        with path.open('w')as f:
            f.write(f'{n} {len(M)}\n')
            for cell in M:f.write(' '.join(map(str,cell))+'\n')
        with path.with_suffix('.out').open('w')as log:r=subprocess.run([str(ranknative),str(path),str(report)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
        assert r.returncode==0,('bounded second minor rank stopped',value,r.returncode);rankreports[str(value)]=json.loads(report.read_text());print('SECOND_ORIGINAL_MINOR_QQ',value,rankreports[str(value)]['rank'],'seconds',time.monotonic()-begin,flush=True)
    two2=n-rankreports['2']['rank'];four2=n-rankreports['4']['rank'];common0=min(jets['Delta_zero_order_lower_bound'],zero2);common2=min(jets['Delta_two_order_lower_bound'],two2);common4=min(jets['Delta_four_order_lower_bound'],four2);bound=gcddegree-common0-common2-common4;assert 0<=bound<112
    pins=[ALT,LEGACY,PIVOTS,'code/first_I_simple_xy_one_source.py','code/first_I_tau_line_determinant_prefix.cpp','code/exact_univariate_polynomial_module_rank.cpp','code/first_I_tau_line_modular_minor.cpp','code/first_I_tau_line_assignment.cpp','code/first_I_tau_line_integer_leading_rank.cpp','code/first_I_constant_prefix_reverse.cpp','code/verify_first_I_tau_line_degree_bounds.py','certificates/first_I_xy_one_tau_line_minor.json.gz','certificates/first_I_tau_line_bounded_column_jet_bounds.json.gz']+['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_'+s+'.json'for s in['generic_three_parameter_AS_family','fifteen_necessary_quadrics']]
    result={'status':'CHAR0_TWO_ORIGINAL_MINORS_COMMON_SUPPORT_BOUND_WITH_UNIT_LEADING_COEFFICIENT','scope':indexed['scope'],'two_fresh_prefix_and_modular_determinant_records':prefixrecords,'prime':prime,'first_char0_degree_and_reduced_degree':572,'modular_gcd_degree_bound_for_char0_gcd':gcddegree,'modular_gcd':list(map(int,h.coeffs())),'full_modular_Bezout_coefficients':[list(map(int,s.coeffs())),list(map(int,t.coeffs()))],'second_minor_assignment_witnesses':w,'second_minor_zero_order_lower_bound':zero2,'second_minor_closed_QQ_rank_records':rankreports,'common_known_zero_orders':[common0,common2,common4],'unprocessed_AS_linear_exception_count_upper_bound':bound,'actual_altered_gcd_rejected':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The first polynomial degree is preserved modulo the prime;this is essential to the char0 Gauss/gcd lemma.','Only a char0 gcd degree upper bound is inferred;no factor is lifted from a modular root.','Both minors use the same source columns,so the proved augmented rank upper bound applies unchanged.','AS sufficiency,remaining coefficient values,and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'knownorders',common0,common2,common4,'remaining',bound,'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute(args.generate)
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'two-original-minor common-support replay mismatch'
