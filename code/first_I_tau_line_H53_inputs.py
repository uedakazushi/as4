"""Fresh original sources and bounded unit-prefix replay for the H53 field."""
import hashlib,itertools,json,os,struct,subprocess
from pathlib import Path
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_xy_one_source import source_data


def rebuild(work,data):
    work.mkdir(parents=True,exist_ok=True);model=data['field_model'];sources,targets,spec=source_data(work);assert spec['fresh_source_sha256']==data['fresh_universal_source_sha256'];n=len(model['source_keys']);assert n==304 and len(set(model['source_keys']))==304
    pp='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt';seq=list(map(int,(ROOT/pp).read_text().split()));assert seq[1]==828 and len(set(seq[2::2]))==828 and max(seq[2::2])<1665
    mons=[sum(w.count(i)<<(4*i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];rows=sorted(set(mons)-set(seq[3::2]));assert len(rows)==537 and rows==model['all537_original_residual_rows']
    source=work/'original.bin'
    with source.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,0,1665,3))
        for k,col in enumerate(sources+targets):
            out.write(struct.pack('<II',k,len(col)))
            for row,p in sorted(col.items()):
                terms=[(e,int(c))for e,c in enumerate(p.coeffs())if c];out.write(struct.pack('<QI',mons[row],len(terms)))
                for e,c in terms:s=str(c).encode();out.write(struct.pack('<II',e,len(s)));out.write(s)
    selection=work/'selection.txt';selection.write_text(data['selection_literal']);sel=list(map(int,selection.read_text().split()));assert sel[:3]==[304,2,537]and sel[3:307]==model['source_keys']and sel[307:309]==[1666,1667]
    g=model['field_polynomial'];assert g==list(map(int,archive('certificates/first_I_tau_line_explicit_exception_polynomial.json.gz')['explicit_remaining_exception_polynomial']));field=work/'g_poly.txt';field.write_text(str(len(g))+' '+' '.join(map(str,g))+'\n');allrows=work/'all_rows.txt';allrows.write_text('537 '+' '.join(map(str,rows))+'\n')
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=work/'unit_prefix';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_tau_line_H53_unit_prefix.cpp'),'/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0','-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    with(work/'unit_prefix.out').open('w')as log:r=subprocess.run([str(binary),str(source),str(ROOT/pp),str(selection),str(field),str(work)],stdout=log,stderr=subprocess.STDOUT,env=env,timeout=130)
    assert r.returncode==0,'bounded fresh H53 unit prefix stopped';unit=json.loads((work/'unit_prefix_report.json').read_text());assert unit['status']=='EXACT_PREFIX828_ALL_DIVISORS_UNITS_IN_IRREDUCIBLE_H53'and unit['prefix_rank']==828 and unit['max_checked_polynomial_degree']<53
    b=(work/'residual.bin').read_bytes();pos=0
    def u32():
        nonlocal pos
        v=struct.unpack_from('<I',b,pos)[0];pos+=4;return v
    def u64():
        nonlocal pos
        v=struct.unpack_from('<Q',b,pos)[0];pos+=8;return v
    assert u32()==0x4153344B and u32()==0 and u32()==304 and u32()==2;fresh={}
    for j in range(306):
        k,nz=u32(),u32();col={}
        for h in range(nz):
            row,nn=u64(),u32();coeff={}
            for z in range(nn):e,size=u32(),u32();coeff[e]=int(b[pos:pos+size]);pos+=size
            col[str(row)]=[coeff.get(e,0)for e in range(max(coeff)+1)]
        fresh[k]=col
    assert pos==len(b)
    for key,expected in zip(model['source_keys']+[1666,1667],model['sources']+model['targets']):assert fresh[key]==expected,('fresh H53 source/target polynomial differs',key)
    return {'residual':work/'residual.bin','field':field,'rows':allrows,'unit_report':unit,'env':env,'fresh_residual_sha256':hashlib.sha256(b).hexdigest()}


def write_weights(path,coefficients):
    assert len(coefficients)==304*53
    with path.open('w')as f:
        for j,c in enumerate(coefficients):f.write(str(j)+'\t'+c+'\n')
