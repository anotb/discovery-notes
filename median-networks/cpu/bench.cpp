#define NOMINMAX
#include "platform.hpp"
#include <immintrin.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

using Kernel = void(*)(const int32_t*, int32_t*, int);
#include "kernels.inc"

constexpr int windows = 1024;
constexpr int repeats = 36;
using Clock = std::chrono::steady_clock;
volatile uint64_t sink = 0;

struct Group {
    int size, index, mode, dist;
    std::vector<int32_t> input,expected,out;
    std::array<std::vector<int>, repeats> order;
    Group(int n, int ix, int m, int d):size(n),index(ix),mode(m),dist(d),
        input(windows*n), expected(windows*2), out(windows*2) {
        std::mt19937 data(837101+37*n+701*d);
        std::mt19937 scheduling(4093307+n*113+m*23+d*5);
        for(int w=0;w<windows;w++){
            std::vector<int32_t> row(n);
            for(int i=0;i<n;i++){
                // Signed full-width random inputs, or signed eight-valued data with ties.
                uint32_t bits=data();
                int32_t v=dist? int32_t(bits%8)-4 : int32_t(bits);
                // Include extreme values, already sorted, reversed, and constant windows.
                if(w==0) v=i%2? INT32_MIN:INT32_MAX;
                if(w==1) v=i;
                if(w==2) v=-i;
                if(w==3) v=INT32_MAX;
                row[i]=v;
                int off = m ? w*n+i : (w/8)*n*8+i*8+(w%8);
                input[off]=v;
            }
            std::sort(row.begin(),row.end());
            for(int i=0;i<2;i++) {
                int off=m?2*w+i:(w/8)*16+i*8+w%8;
                expected[off]=row[n/2-1+i];
            }
        }
        std::vector<int> perm(kernels[index].size());
        for(int j=0;j<int(perm.size());j++)perm[j]=j;
        for(int r=0;r<repeats;r+=int(perm.size())){
            std::shuffle(perm.begin(),perm.end(),scheduling);
            int end=std::min(repeats,r+int(perm.size()));
            for(int j=r;j<end;j++){order[j]=perm;std::rotate(perm.begin(),perm.begin()+1,perm.end());}
            std::shuffle(order.begin()+r,order.begin()+end,scheduling);
        }
    }
    [[noreturn]] void error(int k) {
        std::cerr<<"Incorrect kernel "<<size<<" "<<mode<<" "<<dist<<" "<<k<<"\n";std::exit(2);
    }
    void check(){
        for(int k=0;k<int(kernels[index].size());k++){
            auto fn=kernels[index][k][mode];
            for(int j=0;j<6;j++)fn(input.data(),out.data(),windows);
            if(expected!=out)error(k);
        }
    }
    void time(int r){
        const int loops=mode?12:64;
        for(int position=0;position<int(kernels[index].size());position++){
            int k=order[r][position];auto fn=kernels[index][k][mode];
            fn(input.data(),out.data(),windows);
            auto start=Clock::now();
            for(int j=0;j<loops;j++)fn(input.data(),out.data(),windows);
            auto stop=Clock::now();
            if(expected!=out)error(k);
            sink+=uint32_t(out[(r*41)%out.size()]);
            double ns=std::chrono::duration<double,std::nano>(stop-start).count()/(loops*windows);
            std::printf("%d,%s,%s,%d,%d,%s,%.8f\n",size,mode?"scalar":"avx2",dist?"ties":"uniform",
                r,position,labels[index][k],ns);
        }
    }
};
int main(int argc,char** argv){
    int cpu=argc>1?std::atoi(argv[1]):10;
    if(!pin_cpu(cpu))return 3;
    std::cerr<<"logical CPU "<<current_cpu()<<", compiler "<<compiler_version()<<"\n";
    std::vector<Group> g;
    for(int s=0;s<6;s++)for(int m=0;m<2;m++)for(int d=0;d<2;d++)g.emplace_back(50+2*s,s,m,d);
    for(auto& x:g)x.check();
    // Bring this core up to active frequency using all implementations.
    auto start=Clock::now();
    while(Clock::now()-start < std::chrono::milliseconds(350))
        for(auto& x:g)x.check();
    std::puts("N,mode,data,round,position,network,ns_per_window");
    std::array<int,24> order;
    for(int i=0;i<24;i++)order[i]=i;
    std::mt19937 schedule(176685);
    for(int r=0;r<repeats;r++){
        std::shuffle(order.begin(),order.end(),schedule);
        for(auto i:order)g[i].time(r);
    }
    std::cerr<<"checked "<<g.size()<<" input/layout cases, "<<current_cpu()<<" at end; sink "<<sink<<"\n";
}
