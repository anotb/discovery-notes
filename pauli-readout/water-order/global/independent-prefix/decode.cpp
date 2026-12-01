// Independent decoder for the H2O deterministic prefix-clique witness stream.
// One invocation checks one entire part. No original search source is included.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#if defined(__AVX2__) || defined(_M_AVX2)
#include <immintrin.h>
#define PREFIX_SIMD 1
#else
#define PREFIX_SIMD 0
#endif
#ifdef _MSC_VER
#include <intrin.h>
#endif
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U=unsigned;using Id=std::int16_t;using Mask=std::uint16_t;using Mass=std::uint64_t;
using Order=std::array<int,14>;
const int K=322,N=1857,B=4544;
const Mass FACT[]={1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800,479001600,6227020800ULL,87178291200ULL};
constexpr unsigned END=(1u<<14)-1;
void demand(bool ok,const char* why){if(!ok) throw std::runtime_error(why);}
int pc(U n){
#if defined(_MSC_VER) && (defined(_M_IX86) || defined(_M_X64))
    return int(__popcnt(n));
#elif defined(__clang__) || defined(__GNUC__)
    return __builtin_popcount(n);
#else
    int count=0;while(n){n&=n-1;++count;}return count;
#endif
}
Mask before(const Order& o,U x){
    U odd=0,ans=0;
    for(int j=13;j>=0;--j){const int q=o[j];ans|=odd<<q;odd^=(x>>q)&1;}
    return Mask(ans);
}
struct Term{Mask x,bare;int signature;};
struct Source{
    std::array<Term,N> t{};std::vector<Mask> signatures;
    explicit Source(const std::string& path) {
        std::ifstream file(path);std::vector<std::string> labels;std::string w;int count=0;
        while(file>>w){demand(w.size()==14&&w.find_first_not_of("IXYZ")==w.npos,"invalid source");
            ++count;if(w!=std::string(14,'I'))labels.push_back(w);}
        std::sort(labels.begin(),labels.end());demand(count==1858&&labels.size()==N&&std::adjacent_find(labels.begin(),labels.end())==labels.end(),"source cardinality");
        Order usual{};std::iota(usual.begin(),usual.end(),0);
        std::map<Mask,int> lookup;
        for(int i=0;i<N;++i){U x=0,z=0;const auto& s=labels[i];
            for(int j=0;j<14;++j){x|=U(s[j]=='X'||s[j]=='Y')<<j;z|=U(s[j]=='Z'||s[j]=='Y')<<j;}
            auto item=lookup.emplace(Mask(x),int(signatures.size()));
            if(item.second)signatures.push_back(Mask(x));
            t[i]={Mask(x),Mask(z^before(usual,x)),item.first->second};}
    }
};
struct Layout{
    std::array<std::vector<int>,1<<14> children;
    std::array<Mass,1<<14> mass{};
    std::vector<Order> roots;
    Layout(){
        const std::vector<std::vector<int>> classes={{0,1,4},{5,6},{7,8,11},{12,13}};
        for(unsigned m=0;m<=END;++m){
            U forbidden=m;Mass stabilizer=1;
            for(const auto& g:classes){
                int free=0;
                for(int k:g)if(!(m&(1u<<k))){if(free)forbidden|=1u<<k;++free;}
                stabilizer*=FACT[free];
            }
            if(!m)forbidden|=0x3f80u;
            for(int k=0;k<14;++k)if(!(forbidden&(1u<<k)))children[m].push_back(k);
            mass[m]=m?(288/stabilizer)*FACT[14-pc(m)]:FACT[14];
        }
        for(int a:children[0])for(int b:children[1u<<a])for(int c:children[(1u<<a)|(1u<<b)]){
            Order p{};p[0]=a;p[1]=b;p[2]=c;roots.push_back(p);}
        demand(roots.size()==211,"wrong root count");
    }
};
inline bool all_edges_scalar(Mask x,Mask z,Mask X,Mask Z,U fixed){
    const U diff=(x&Z)^(z&X);
    if(!diff)return false;
    if((diff&fixed)||((pc(diff)&1)!=0))return true;
    U a=x&~fixed,b=X&~fixed;return a==0||b==0||a==b;
}
struct Scratch{
    std::array<Mask,N> z{},scores{};
    std::array<Id,N> next{};
    std::array<Id,B> head{};
    alignas(32) Mask packed_x[K+16]{},packed_z[K+16]{};
    std::vector<Mask> string_z;
    explicit Scratch(size_t signatures):string_z(signatures){}
    bool addable(Mask x,Mask z,U fixed,int count)const{
        int i=0;
#if PREFIX_SIMD
        const auto zero=_mm256_setzero_si256(),ones=_mm256_set1_epi16(1);
        const auto vx=_mm256_set1_epi16(x),vz=_mm256_set1_epi16(z),vf=_mm256_set1_epi16(short(fixed));
        const auto vax=_mm256_set1_epi16(short(x&~fixed));
        for(;i+16<=count;i+=16){
            auto X=_mm256_load_si256(reinterpret_cast<const __m256i*>(packed_x+i));
            auto Z=_mm256_load_si256(reinterpret_cast<const __m256i*>(packed_z+i));
            auto d=_mm256_xor_si256(_mm256_and_si256(vx,Z),_mm256_and_si256(vz,X));
            auto remaining=_mm256_cmpeq_epi16(_mm256_and_si256(d,vf),zero);
            if(_mm256_testz_si256(remaining,remaining))continue;
            auto noedge=_mm256_cmpeq_epi16(d,zero);
            if(!_mm256_testz_si256(noedge,noedge))return false;
            if(!(x&~fixed))continue;
            auto bx=_mm256_andnot_si256(vf,X);
            auto same=_mm256_or_si256(_mm256_cmpeq_epi16(vax,bx),_mm256_cmpeq_epi16(bx,zero));
            remaining=_mm256_andnot_si256(same,remaining);
            if(_mm256_testz_si256(remaining,remaining))continue;
            auto v=_mm256_xor_si256(d,_mm256_srli_epi16(d,8));
            v=_mm256_xor_si256(v,_mm256_srli_epi16(v,4));
            v=_mm256_xor_si256(v,_mm256_srli_epi16(v,2));
            v=_mm256_xor_si256(v,_mm256_srli_epi16(v,1));
            auto even=_mm256_cmpeq_epi16(_mm256_and_si256(v,ones),zero);
            if(!_mm256_testz_si256(even,remaining))return false;
        }
#endif
        for(;i<count;++i)if(!all_edges_scalar(x,z,packed_x[i],packed_z[i],fixed))return false;
        return true;
    }
    void witness(const Source& s,const Order& p,int depth,U used,unsigned attempt){
        // Complete the prefix lexicographically. Strip/restore JW Z strings from the
        // actual Pauli words, independently of the search's crossed-mode matrix.
        Order full=p;int k=depth;
        for(int q=0;q<14;++q)if(!(used&(1u<<q)))full[k++]=q;
        for(size_t j=0;j<string_z.size();++j)string_z[j]=before(full,s.signatures[j]);
        std::uint32_t rng=2166136261u;
        for(int i=0;i<depth;++i)rng=(rng^U(p[i]+1))*16777619u;
        rng+=attempt*0x9e3779b9u;
        int highest=0;
        for(int i=0;i<N;++i){
            auto a=s.t[i];z[i]=a.bare^string_z[a.signature];
            U occ=a.x|z[i];rng^=rng<<13;rng^=rng>>17;rng^=rng<<5;
            int priority=(1+attempt%3)*pc(occ&used)+pc(occ)+(attempt%2)*pc(a.x);
            scores[i]=Mask(priority*64+(rng&63));highest=std::max<int>(highest,scores[i]);
        }
        head.fill(-1);
        for(int i=N-1;i>=0;--i){auto h=scores[i];next[i]=head[h];head[h]=Id(i);}
        int count=0;
        for(int h=highest;h>=0;--h)for(int j=head[h];j>=0;j=next[j]){
            if(!addable(s.t[j].x,z[j],used,count))continue;
            packed_x[count]=s.t[j].x;packed_z[count]=z[j];
            if(++count==K)return;
        }
        throw std::runtime_error("indicated attempt failed to form a 322-clique");
    }
};
struct Audit{
    const Source& s;const Layout& layout;Scratch sc;
    std::ifstream stream;
    Mass nodes=0,certs=0,open=0,pass_mass=0,open_mass=0;

    Audit(const Source& w,const Layout& l,const std::string& base):s(w),layout(l),sc(w.signatures.size()),
        stream(base+".bin",std::ios::binary){demand(bool(stream),"missing prefix stream");}
    void tree(Order p,int d,U used){
        int code=stream.get();demand(code!=EOF,"premature end of record stream");++nodes;
        if(code==0){
            demand(d<14,"leaf requested branching");
            Mass check=0;
            for(int k:layout.children[used]){p[d]=k;U u=used|(1u<<k);check+=layout.mass[u];tree(p,d+1,u);}
            demand(check==layout.mass[used],"child orbit masses disagree");return;
        }
        if(code==255){
            demand(d==14,"unresolved marker before leaf");
            std::cout<<"S";
            for(int k:p)std::cout<<' '<<k;
            std::cout<<'\n';
            ++open;open_mass+=layout.mass[used];return;
        }
        demand(d>=7&&code>=1&&code<=(d==14?20:3),"invalid witness attempt");
        sc.witness(s,p,d,used,U(code-1));
        ++certs;pass_mass+=layout.mass[used];
    }
    void run(int i){
        Order p=layout.roots.at(i);const U used=(1u<<p[0])|(1u<<p[1])|(1u<<p[2]);
        tree(p,3,used);demand(stream.get()==EOF,"extra record bytes");
        demand(pass_mass+open_mass==layout.mass[used],"root coverage mismatch");
        std::cout<<"R "<<i<<' '<<nodes<<' '<<certs<<' '<<open<<' '<<pass_mass<<' '<<open_mass<<'\n';
    }
};
int main(int argc,char** argv){
    try{
        demand(argc==4,"usage: replay source-filename snapshot-folder part-number");
        int i=std::stoi(argv[3]);demand(i>=0&&i<211,"invalid root number");
        Source source(argv[1]);Layout layout;
        Audit check(source,layout,std::string(argv[2])+"/part-"+std::to_string(i));check.run(i);return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
