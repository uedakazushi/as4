// Bounded split-prime Dixon discovery on the ORIGINAL integer Q(omega) matrix.
// Success requires exact verification of every original row, including rows
// outside the selected square minor. No modular rank claim proves membership.
#include <flint/nmod_mat.h>
#include <flint/fmpq.h>
#include <flint/fmpz_vec.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <future>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U = uint64_t;
using I = __int128_t;
using UI = __uint128_t;
using Clock = std::chrono::steady_clock;
static void require(bool b, const char* s) { if (!b) throw std::runtime_error(s); }
template<class T> T read(FILE* f) {
    T a; require(fread(&a, sizeof(a), 1, f)==1, "truncated input"); return a;
}
struct Entry { uint32_t row, col; int64_t u,v; };
struct Term { uint32_t index; U a[2]; };
struct Factor { U inverse[2]; std::vector<Term> lower,upper; };
static U residue(I a,U p) { I r=a%p; return r<0 ? U(r+p):U(r); }
static U modpow(U a,U e,U p) { U b=1; for(;e;e>>=1,a=a*a%p) if(e&1)b=b*a%p;return b; }
struct Reader {
    std::string dir;
    FILE* open(const char* name) { FILE* f=fopen((dir+"/"+name).c_str(),"rb"); require(f,"missing input");return f; }
};

int main(int argc,char** argv) {
    try {
        require(argc==2,"usage: first_I_sparse_padic INPUT_DIRECTORY");
        Reader reader{argv[1]}; auto start=Clock::now();
        std::remove((reader.dir+"/coordinates.tsv").c_str());
        std::remove((reader.dir+"/native_status.json").c_str());
        auto seconds=[&](){return std::chrono::duration<double>(Clock::now()-start).count();};
        U p,w[2],nnz,nres; size_t nr,n,np,ns,cap,budget;
        std::ifstream header(reader.dir+"/header.txt");
        header>>p>>w[0]>>w[1]>>nr>>n>>np>>ns>>cap>>budget>>nnz>>nres;
        require(bool(header)&&p< (U(1)<<30)&&p>3&&n<=15000&&nr<=20000&&ns<=6000&&n==np+ns,
                "header dimensions/prime outside finite gates");
        require(cap<=1024&&budget<=1200&&nnz<=3000000&&nres<=ns*ns,"finite budget exceeded");
        require(w[0]!=w[1]&&(w[0]*w[0]+w[0]+1)%p==0&&(w[1]*w[1]+w[1]+1)%p==0,"wrong split roots");
        std::vector<uint32_t> selected(n);std::vector<int> positions(nr,-1);
        FILE* f=reader.open("selected_rows.bin");
        for(size_t i=0;i<n;++i) {selected[i]=read<uint32_t>(f);require(selected[i]<nr&&positions[selected[i]]==-1,"bad selected row");positions[selected[i]]=i;}fclose(f);
        std::vector<Entry> entries;entries.reserve(nnz);std::vector<UI> rowbound(nr,0);
        f=reader.open("source.bin");
        for(U k=0;k<nnz;++k) {
            Entry e; e.row=read<uint32_t>(f);e.col=read<uint32_t>(f);e.u=read<int64_t>(f);e.v=read<int64_t>(f);
            require(e.row<nr&&e.col<n&&I(e.u)>-(I(1)<<60)&&I(e.u)<(I(1)<<60)&&I(e.v)>-(I(1)<<60)&&I(e.v)<(I(1)<<60),"bad source entry");
            rowbound[e.row]+= (e.u<0?-I(e.u):I(e.u))+2*(e.v<0?-I(e.v):I(e.v));entries.push_back(e);
        }fclose(f);
        std::vector<int64_t> bu(nr),bv(nr); UI maxrhs=0;
        f=reader.open("rhs.bin");for(size_t i=0;i<nr;++i) {
            bu[i]=read<int64_t>(f);bv[i]=read<int64_t>(f);
            maxrhs=std::max(maxrhs,UI(bu[i]<0?-I(bu[i]):I(bu[i])));maxrhs=std::max(maxrhs,UI(bv[i]<0?-I(bv[i]):I(bv[i])));
        }fclose(f);
        UI bound=*std::max_element(rowbound.begin(),rowbound.end());
        require(maxrhs+(p+2)*bound < (UI(1)<<125),"signed128 safety bound failed");
        std::vector<Factor> factors(np);
        f=reader.open("factors.bin");
        for(size_t i=0;i<np;++i) {
            auto nl=read<uint32_t>(f),nu=read<uint32_t>(f);require(nl<=nr&&nu<=n,"bad factor sizes");
            for(int e=0;e<2;++e) {factors[i].inverse[e]=read<U>(f);require(factors[i].inverse[e]<p,"bad inverse");}
            for(int kind=0;kind<2;++kind) for(size_t k=0;k<(kind?nu:nl);++k) {
                Term t;t.index=read<uint32_t>(f);t.a[0]=read<U>(f);t.a[1]=read<U>(f);
                require(t.index>i&&t.index<n&&t.a[0]<p&&t.a[1]<p,"bad triangular factor");
                (kind?factors[i].upper:factors[i].lower).push_back(t);
            }
        }fclose(f);
        nmod_mat_t matrix[2],inverse[2];
        for(int e=0;e<2;++e) {nmod_mat_init(matrix[e],ns,ns,p);nmod_mat_init(inverse[e],ns,ns,p);}
        f=reader.open("residual.bin");
        for(U k=0;k<nres;++k) {
            auto i=read<uint32_t>(f),j=read<uint32_t>(f);U a=read<U>(f),b=read<U>(f);
            require(i<ns&&j<ns&&a<p&&b<p,"bad Schur entry");
            nmod_mat_entry(matrix[0],i,j)=a;nmod_mat_entry(matrix[1],i,j)=b;
        }fclose(f);
        std::cout<<"MODULAR_INVERSE_BEGIN "<<ns<<" seconds "<<seconds()<<std::endl;
        auto inv0=std::async(std::launch::async,[&](){return nmod_mat_inv(inverse[0],matrix[0]);});
        int good1=nmod_mat_inv(inverse[1],matrix[1]); int good0=inv0.get();
        require(good0&&good1,"bad prime: selected residual not invertible in both embeddings");
        for(int e=0;e<2;++e)nmod_mat_clear(matrix[e]);
        std::cout<<"MODULAR_INVERSE_READY seconds "<<seconds()<<std::endl;
        require(seconds()<budget,"inverse exceeded finite time budget");
        auto solve=[&](std::vector<U> rhs,int e) {
            std::vector<U> x(n);
            for(size_t i=0;i<np;++i) for(const auto& t:factors[i].lower)
                rhs[t.index]=(rhs[t.index]+p-t.a[e]*rhs[i]%p)%p;
            for(size_t i=0;i<ns;++i) {
                UI dot=0;for(size_t j=0;j<ns;++j)dot+=UI(nmod_mat_entry(inverse[e],i,j))*rhs[np+j];
                x[np+i]=dot%p;
            }
            for(size_t back=np;back>0;--back) {
                size_t i=back-1;UI dot=0;for(const auto& t:factors[i].upper)dot+=UI(t.a[e])*x[t.index];
                x[i]=(factors[i].inverse[e]*rhs[i]%p+p-U(dot%p))%p;
            }
            return x;
        };
        std::vector<I> ru(n),rv(n);for(size_t i=0;i<n;++i){ru[i]=bu[selected[i]];rv[i]=bv[selected[i]];}
        fmpz* accum=_fmpz_vec_init(2*n);fmpz_t power,modulus;fmpz_init_set_ui(power,1);fmpz_init(modulus);
        std::vector<fmpq> rationals(2*n);for(auto& q:rationals)fmpq_init(&q);
        U inverse_difference=modpow((w[1]+p-w[0])%p,p-2,p);
        bool passed=false;size_t digits=0;
        for(size_t iteration=1;iteration<=cap&&seconds()<budget;++iteration) {
            std::vector<U> r0(n),r1(n);
            for(size_t i=0;i<n;++i){U a=residue(ru[i],p),b=residue(rv[i],p);r0[i]=(a+w[0]*b)%p;r1[i]=(a+w[1]*b)%p;}
            auto future=std::async(std::launch::async,[&](){return solve(r0,0);});auto x1=solve(r1,1);auto x0=future.get();
            std::vector<U> du(n),dv(n);
            for(size_t i=0;i<n;++i) {
                dv[i]=(x1[i]+p-x0[i])*inverse_difference%p;du[i]=(x0[i]+p-w[0]*dv[i]%p)%p;
                fmpz_addmul_ui(accum+i,power,du[i]);fmpz_addmul_ui(accum+n+i,power,dv[i]);
            }
            for(const auto& a:entries) if(positions[a.row]>=0) {
                size_t i=positions[a.row],j=a.col;
                ru[i]-=I(a.u)*du[j]-I(a.v)*dv[j];
                rv[i]-=I(a.u)*dv[j]+I(a.v)*du[j]-I(a.v)*dv[j];
            }
            for(size_t i=0;i<n;++i) {require(ru[i]%p==0&&rv[i]%p==0,"nondivisible Dixon residual: incorrect LU export");ru[i]/=p;rv[i]/=p;}
            fmpz_mul_ui(power,power,p);digits=iteration;
            if((iteration&(iteration-1))==0||iteration==cap) {
                size_t count=0;for(size_t i=0;i<2*n;++i)if(fmpq_reconstruct_fmpz(&rationals[i],accum+i,power))++count;
                std::cout<<"DIXON_DIGITS "<<iteration<<" reconstructed "<<count<<"/"<<2*n<<" seconds "<<seconds()<<std::endl;
                if(count!=2*n)continue;
                fmpz_t denominator,scale;fmpz_init_set_ui(denominator,1);fmpz_init(scale);
                for(auto& q:rationals)fmpz_lcm(denominator,denominator,fmpq_denref(&q));
                fmpz* weights=_fmpz_vec_init(2*n);fmpz* result=_fmpz_vec_init(2*nr);
                for(size_t i=0;i<2*n;++i){fmpz_divexact(scale,denominator,fmpq_denref(&rationals[i]));fmpz_mul(weights+i,scale,fmpq_numref(&rationals[i]));}
                for(const auto& a:entries) {
                    fmpz_addmul_si(result+a.row,weights+a.col,a.u);fmpz_submul_si(result+a.row,weights+n+a.col,a.v);
                    fmpz_addmul_si(result+nr+a.row,weights+n+a.col,a.u);
                    fmpz_addmul_si(result+nr+a.row,weights+a.col,a.v);fmpz_submul_si(result+nr+a.row,weights+n+a.col,a.v);
                }
                size_t errors=0;for(size_t i=0;i<nr;++i){fmpz_mul_si(scale,denominator,bu[i]);if(!fmpz_equal(result+i,scale))++errors;fmpz_mul_si(scale,denominator,bv[i]);if(!fmpz_equal(result+nr+i,scale))++errors;}
                std::cout<<"EXACT_ALL_ROW_REPLAY errors "<<errors<<" rows "<<nr<<" seconds "<<seconds()<<std::endl;
                _fmpz_vec_clear(weights,2*n);_fmpz_vec_clear(result,2*nr);fmpz_clear(denominator);fmpz_clear(scale);
                if(!errors){passed=true;break;}
            }
        }
        if(passed) {
            std::ofstream out(reader.dir+"/coordinates.tsv");
            for(size_t i=0;i<n;++i){char* a=fmpq_get_str(nullptr,10,&rationals[i]);char* b=fmpq_get_str(nullptr,10,&rationals[n+i]);out<<i<<'\t'<<a<<'\t'<<b<<'\n';flint_free(a);flint_free(b);}
            std::ofstream status(reader.dir+"/native_status.json");status<<"{\"status\":\"EXACT_INTEGER_ALL_ROW_IDENTITY\",\"digits\":"<<digits<<",\"rows\":"<<nr<<",\"seconds\":"<<seconds()<<"}\n";
            std::cout<<"PASS_EXACT_INTEGER_ALL_ROWS digits "<<digits<<" seconds "<<seconds()<<std::endl;
        } else std::cout<<"FINITE_DISCOVERY_BUDGET_EXHAUSTED digits "<<digits<<" seconds "<<seconds()<<std::endl;
        for(auto& q:rationals)fmpq_clear(&q);_fmpz_vec_clear(accum,2*n);fmpz_clear(power);fmpz_clear(modulus);
        for(int e=0;e<2;++e)nmod_mat_clear(inverse[e]);
        return passed?0:2;
    } catch(const std::exception& e) {std::cerr<<"NO_PROOF_OUTPUT: "<<e.what()<<std::endl;return 1;}
}
