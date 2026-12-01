// Independent replay of the disjoint water prefix cylinders. C++17.
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#ifdef _MSC_VER
#include <intrin.h>
inline int pop(unsigned x){return __popcnt(x);}
#else
inline int pop(unsigned x){return __builtin_popcount(x);}
#endif
using Perm=std::array<int,14>;
constexpr int targets=322, sites=14, size=1857;
constexpr uint32_t domain=(1u<<14)-1;
void require(bool v,const char* message){if(!v)throw std::runtime_error(message);}
struct Word{unsigned x,z;int pattern;};
struct Corpus{std::array<Word,size> words;std::vector<unsigned> patterns;};
Corpus read_words(const char* name){
    std::ifstream in(name);std::vector<std::string> lines;std::string w;int identities=0;
    while(in>>w){if(w==std::string(14,'I'))++identities;else lines.push_back(w);}
    require(identities==1&&lines.size()==size,"wrong input size");
    std::sort(lines.begin(),lines.end());require(std::adjacent_find(lines.begin(),lines.end())==lines.end(),"duplicate word");
    Corpus corpus{};std::array<int,1<<14> ids{};ids.fill(-1);
    for(int j=0;j<size;++j){
        auto& t=corpus.words[j];require(lines[j].size()==14,"bad word length");
        for(int i=0;i<14;++i){
            char a=lines[j][i];require(a=='I'||a=='X'||a=='Y'||a=='Z',"bad Pauli");
            if(a=='X'||a=='Y')t.x|=1u<<i;
            if(a=='Y'||a=='Z')t.z|=1u<<i;
        }
        if(ids[t.x]<0){ids[t.x]=int(corpus.patterns.size());corpus.patterns.push_back(t.x);}
        t.pattern=ids[t.x];
    }
    return corpus;
}
struct Type{std::vector<int> labels;};
const std::array<Type,8> types={Type{{0,1,4}},Type{{2}},Type{{3}},Type{{5,6}},
                               Type{{7,8,11}},Type{{9}},Type{{10}},Type{{12,13}}};
struct Node{Perm p{};int d=0;unsigned assigned=0;uint64_t labelings=1;};
std::vector<Node> children(const Node& node){
    std::vector<Node> result;
    for(const auto& type:types){
        int first=-1,remain=0;
        for(int k:type.labels)if(!(node.assigned&(1u<<k))){if(first<0)first=k;++remain;}
        if(!remain||(!node.d&&first>=7))continue;
        Node n=node;n.p[n.d++]=first;n.assigned|=1u<<first;n.labelings*=remain*(node.d?1:2);
        result.push_back(n);
    }
    std::sort(result.begin(),result.end(),[&](const Node&a,const Node&b){return a.p[node.d]<b.p[node.d];});
    return result;
}
uint64_t factorial(int n){uint64_t ans=1;for(int i=2;i<=n;++i)ans*=i;return ans;}
inline bool forever(unsigned xx,unsigned zz,unsigned yy,unsigned ww,unsigned suffix){
    unsigned mismatch=(xx&ww)^(yy&zz);
    if(!mismatch)return false;
    if(mismatch&~suffix)return true;
    if(pop(mismatch)&1)return true;
    unsigned a=(xx&~yy)&suffix,b=(yy&~xx)&suffix,c=(xx&yy)&suffix;
    return int(a!=0)+int(b!=0)+int(c!=0)<2;
}
struct Prepared {std::array<unsigned,size> z;std::array<int,size> priority,ids;};
bool check_certificate(const Corpus& c,const Node& n,int pass,Prepared& temp){
    Perm completion=n.p;int tail=n.d;
    for(int i=0;i<sites;++i)if(!(n.assigned&(1u<<i)))completion[tail++]=i;
    // Strip each old Jordan-Wigner parity string and put it back in the new order.
    std::array<unsigned,14> new_prefix{};unsigned before=0;
    for(int i:completion){new_prefix[i]=before;before|=1u<<i;}
    std::vector<unsigned> change(c.patterns.size());
    for(size_t k=0;k<c.patterns.size();++k){
        for(int i=0;i<sites;++i)if(c.patterns[k]&(1u<<i))change[k]^=((1u<<i)-1)^new_prefix[i];
    }
    uint32_t rng=2166136261u;
    for(int i=0;i<n.d;++i)rng=(rng^uint32_t(n.p[i]+1))*16777619u;
    rng+=uint32_t(pass)*0x9e3779b9u;
    for(int i=0;i<size;++i){
        unsigned x=c.words[i].x,z=c.words[i].z^change[c.words[i].pattern];
        temp.z[i]=z;rng^=rng<<13;rng^=rng>>17;rng^=rng<<5;
        int rank=(1+pass%3)*pop((x|z)&n.assigned)+pop(x|z)+(pass%2)*pop(x);
        temp.priority[i]=rank*64+int(rng&63);temp.ids[i]=i;
    }
    std::sort(temp.ids.begin(),temp.ids.end(),[&](int i,int j){
        return temp.priority[i]!=temp.priority[j]?temp.priority[i]>temp.priority[j]:i<j;
    });
    unsigned suffix=domain^n.assigned;
    std::array<unsigned,targets> chosen_x{},chosen_z{};int used=0;
    for(int i:temp.ids){
        unsigned x=c.words[i].x,z=temp.z[i];int j=0;
        for(;j<used;++j)if(!forever(x,z,chosen_x[j],chosen_z[j],suffix))break;
        if(j==used){chosen_x[used]=x;chosen_z[used]=z;if(++used==targets)return true;}
    }
    return false;
}
struct Report{
    std::vector<Perm> open;uint64_t solved=0,missing=0,leaves=0;uint32_t cursor=0;
};
void visit(const Corpus& c,const Node& n,const std::vector<uint8_t>& tokens,Report& r,Prepared& tmp){
    require(r.cursor<tokens.size(),"truncated proof tree");unsigned action=tokens[r.cursor++];
    if(action==0){
        require(n.d<14,"branch after complete permutation");for(auto child:children(n))visit(c,child,tokens,r,tmp);
    }else if(action==255){
        require(n.d==14,"short prefix called unresolved");r.open.push_back(n.p);r.missing+=n.labelings;
    }else{
        require(n.d>=7&&action<=(n.d==14?20u:3u),"bad success action");
        require(check_certificate(c,n,int(action)-1,tmp),"invalid permanent-conflict clique");
        r.solved+=n.labelings*factorial(14-n.d);++r.leaves;
    }
}
uint32_t read_u32(std::ifstream& f){
    uint32_t n=0;for(int j=0;j<4;++j){int b=f.get();require(b>=0,"truncated stream header");n|=uint32_t(b)<<(8*j);}return n;
}
int main(int argc,char**argv){
    if(argc!=5){std::cerr<<"replay ordered-word-support.txt raw-transcript.bin unresolved-output.txt threads\n";return 2;}
    try{
        Corpus c=read_words(argv[1]);std::ifstream input(argv[2],std::ios::binary);char magic[4];
        require(bool(input.read(magic,4))&&std::string(magic,4)=="WAT1","bad transcript magic");
        std::vector<Node> level{Node{}};
        for(int d=0;d<3;++d){std::vector<Node> next;for(const auto& n:level){auto list=children(n);next.insert(next.end(),list.begin(),list.end());}level=std::move(next);}
        uint32_t count=read_u32(input);require(count==level.size()&&count==211,"root count");
        std::vector<std::vector<uint8_t>> trees(count);
        for(auto& t:trees){
            auto len=read_u32(input);require(len>0&&len<1000000,"invalid subtree length");t.resize(len);
            require(bool(input.read(reinterpret_cast<char*>(t.data()),len)),"truncated subtree");
        }
        require(input.peek()==-1,"trailing input");
        int threads=std::stoi(argv[4]);require(threads>=1&&threads<=32,"invalid thread count");
        std::vector<Report> reports(count);std::atomic<uint32_t> ticket(0);std::atomic<bool> failed(false);
        auto work=[&](){Prepared tmp{};while(!failed.load()){
            uint32_t id=ticket.fetch_add(1);if(id>=count)break;
            try{
                visit(c,level[id],trees[id],reports[id],tmp);
                require(reports[id].cursor==trees[id].size(),"unused subtree records");
                require(reports[id].solved+reports[id].missing==level[id].labelings*factorial(11),"incorrect subtree mass");
                if(id%20==0)std::cout<<"verified shard "<<id<<" / "<<count<<std::endl;
            }catch(const std::exception& e){failed=true;std::cerr<<"shard "<<id<<": "<<e.what()<<std::endl;}
        }};
        std::vector<std::thread> pool;for(int t=0;t<threads;++t)pool.emplace_back(work);for(auto& t:pool)t.join();
        require(!failed,"replay failed");std::ofstream out(argv[3]);uint64_t good=0,missing=0,leaves=0,shorts=0;
        for(const auto& r:reports){good+=r.solved;missing+=r.missing;leaves+=r.leaves;shorts+=r.open.size();
            for(const auto& p:r.open){for(int i=0;i<14;++i)out<<p[i]<<(i==13?'\n':' ');}
        }
        require(bool(out)&&good+missing==factorial(14)&&missing==shorts*288,"wrong cumulative mass");
        std::cout<<"certified_prefixes "<<leaves<<" certified_labeled "<<good<<" residual_leaves "<<shorts
                 <<" residual_labeled "<<missing<<" total "<<good+missing<<std::endl;
    }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 1;}
    return 0;
}
