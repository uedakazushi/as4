#!/usr/bin/env python3
"""An explicit indexed nonzero determinant controlling all three linears.

No determinant expansion or RF membership solve. Fresh universal tau source,
hash-bound old generic membership,actual rank witnesses at tau3 and tau2.
Native828/120s/2GiB;QQ minors304-square under715/1m bounds.
"""
import argparse,base64,hashlib,itertools,json,os,resource,signal,struct,subprocess,time
from flint import fmpq_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data
from first_I_simple_xy_one_tau2_residual_lift import read_constant
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_xy_one_tau_line_minor.json.gz'


def write_constant(path,sources,targets,mons,value):
    with path.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,0,1665,3))
        for key,column in enumerate(sources+targets):
            cells={mons[j]:int(poly(value))for j,poly in column.items()if poly(value)};out.write(struct.pack('<II',key,len(cells)))
            for row,c in sorted(cells.items()):text=str(c).encode();out.write(struct.pack('<QIII',row,1,0,len(text)));out.write(text)


def canonical_constant(C,ns,nt):
    data=bytearray(struct.pack('<IIII',0x4153344B,0,ns,nt))
    for key,column in sorted(C.items()):
        data+=struct.pack('<II',key,len(column))
        for row,c in sorted(column.items()):text=str(c).encode();data+=struct.pack('<QIII',row,1,0,len(text))+text
    return bytes(data)


def compute():
    begin=time.monotonic();signal.alarm(240);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_xy_one_tau_line_minor';work.mkdir(exist_ok=True)
    name='scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion';inputpath='research_inputs/'+name+'.json';parent=archive(inputpath);cp='certificates/'+name+'_certificate.json';closed=archive(cp);proof=parent['proof'];pp=ROOT/proof;assert'\\tag{QBGIG6}'in pp.read_text()and'\\tag{QBGIG7}'in pp.read_text();assert closed['status']=='PASS_UNCONDITIONAL_GENERIC_FIRST_I_NECESSITY_AND_EXHAUSTION_TWELVE_KOSZUL_AS_POINTS'
    assert closed['fresh_original_source_and_descent']['source_columns']==1665 and closed['fresh_original_source_and_descent']['target_keys']==[1666,1667]
    assert closed['fresh_all828_prefix']['status']=='PASS_FRESH_ALL828_QQ_PREFIX_EXPORTED_SELECTED304_SOURCES_AND_TWO_TARGETS'
    assert closed['exact_integer_residual_verification']['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and closed['exact_integer_residual_verification']['all_rows_checked']==494
    for key in['family_input','quadric_input','reflection_input','pivots','selection','completed_row_certificate','proof','source_exporter']:
        assert hashlib.sha256((ROOT/parent[key]).read_bytes()).hexdigest()==parent[key+'_sha256']
    selection=list(map(int,(ROOT/parent['selection']).read_text().split()));assert selection[:3]==[304,2,494]and len(selection)==613;keys=selection[3:307];assert selection[307:309]==[1666,1667];minorrows=selection[309:];assert len(minorrows)==304
    seq=list(map(int,(ROOT/parent['pivots']).read_text().split()));assert seq[1]==828 and len(seq)==1658;prefixkeys=seq[2::2];prefixrows=seq[3::2];columns=prefixkeys+keys;rows=prefixrows+minorrows;assert len(columns)==len(set(columns))==len(rows)==len(set(rows))==1132 and all(0<=k<1665 for k in columns)
    sources,targets,spec=source_data(work);allmons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];where={m:j for j,m in enumerate(allmons)};assert set(rows)<=set(allmons);included={where[m]for m in rows};degrees=[]
    for key in columns:
        degree=max((poly.degree()for j,poly in sources[key].items()if j in included),default=-1);assert degree>=0;degrees.append(int(degree))
    degree_bound=sum(degrees)
    # The parent tau3 verifier independently rebuilt exactly these integers.
    old=archive('research_inputs/first_I_simple_tau3_prefix_300_core_WIP.json.gz');savedpath=work/'old_tau3_state.bin';savedpath.write_bytes(base64.b64decode(old['prefix_checkpoint_base64']));ns,nt,C3=read_constant(savedpath);assert(ns,nt)==(837,3)
    canonical=canonical_constant(C3,ns,nt);expected=archive('research_inputs/first_I_simple_tau3_full_discovery.json.gz')['quotient']['independent_state_sha256'];assert hashlib.sha256(canonical).hexdigest()==expected
    rank3=fmpq_mat([[C3[k].get(row,0)for k in keys]for row in minorrows]).rank();assert rank3==304
    # Independently replay the other closed input to certify vanishing order.
    write_constant(work/'tau2.bin',sources,targets,allmons,2);env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=work/'native';lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
    subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_simple_tau3_prefix_forward.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    with(work/'tau2_native.out').open('w')as out:r=subprocess.run([str(binary),str(work/'tau2.bin'),str(ROOT/parent['pivots']),str(work/'tau2_state.bin')],env=env,stdout=out,stderr=subprocess.STDOUT,timeout=135)
    assert r.returncode==0;_,_,C2=read_constant(work/'tau2_state.bin');rank2=fmpq_mat([[C2[k].get(row,0)for k in keys]for row in minorrows]).rank();assert rank2<=292
    badrows=minorrows[:];badrows[-1]=badrows[0];assert fmpq_mat([[C3[k].get(row,0)for k in keys]for row in badrows]).rank()<304
    nullity=304-rank2;assert degree_bound>=nullity>=12
    pins=[inputpath,cp,parent['completed_row_certificate'],proof,parent['family_input'],parent['quadric_input'],parent['selection'],parent['pivots'],parent['source_exporter'],'code/first_I_simple_xy_one_source.py','code/first_I_simple_tau3_prefix_forward.cpp','code/first_I_constant_prefix_reverse.cpp','certificates/first_I_simple_tau3_three_linears.json.gz','research_inputs/first_I_simple_tau3_prefix_300_core_WIP.json.gz','research_inputs/first_I_simple_tau3_full_discovery.json.gz','certificates/first_I_double_discriminant_all_closed.json.gz']
    result={'status':'UNIFORM_XYONE_TAU_LINE_THREE_LINEARS_OUTSIDE_EXPLICIT_FINITE_INDEXED_DETERMINANT',
        'scope':'x=y=1,t^2=tau,tau!=0,4,Delta(tau)!=0,originalrank6/Punit,both scalar signs',
        'Delta_definition':'det of original normalized polynomial source matrix at the following1132 rows and1132 source columns;not expanded',
        'original_source_columns':columns,'original_monomial_rows':rows,'column_degree_upper_bounds':degrees,'Delta_degree_upper_bound':degree_bound,
        'tau3_nonzero_witness':{'prefix_rank':828,'legacy304_minor_rank_QQ':rank3,'original_selected_minor_rank':1132,'parent_independent_prefix_state_sha256':expected},
        'tau2_vanishing_witness':{'prefix_rank':828,'legacy304_minor_rank_QQ':rank2,'original_selected_minor_rank':828+rank2,'determinant_zero_order_lower_bound':nullity},
        'all_closed_augmented_rank_upper_bound':1132,'old_generic_positive_membership_used_as_dependency':True,
        'all_three_L_necessary_on_the_open_set':True,'unprocessed_AS_linear_exception_count_upper_bound':degree_bound-nullity,
        'actual_duplicate_minor_row_rejected':True,'fresh_universal_source_sha256':spec['fresh_source_sha256'],
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['The old4m-coefficient generic membership theorem is applied with exact source/hash bindings,not freshly reexecuted.','Delta is explicit by finite source/row/column data;its determinant is not expanded or factored.','Only the necessary threeL conditions are extended;AS sufficiency on all tau and fullAS4 remain OPEN.']}
    signal.alarm(0);print(result['status'],'degreebound',degree_bound,'tau2order',nullity,'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'uniform tau-line indexed determinant replay mismatch'
