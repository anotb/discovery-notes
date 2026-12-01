#define NOMINMAX
#include "platform.hpp"
#include <immintrin.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <vector>
constexpr int W=512,H=256,R=40;
using ImageKernel=void(*)(const uint8_t*,uint8_t*);
using Clock=std::chrono::steady_clock;
#include "images.inc"
volatile unsigned sink=0;
int main(int argc,char** argv){
    int cpu=argc>1?std::atoi(argv[1]):10;
    if(!pin_cpu(cpu))return 3;
    constexpr int K=int(sizeof(img)/sizeof(img[0]));
    std::vector<uint8_t> inp[2],expected[2],out(W*H);
    std::mt19937 data(142723);
    for(int d=0;d<2;d++){
        inp[d].resize((W+4)*(H+4));expected[d].resize(W*H);
        for(int y=0;y<H+4;y++)for(int x=0;x<W+4;x++){
            uint32_t r=data();
            inp[d][y*(W+4)+x]=d? (r%20==0?0:r%20==1?255:((x/4+y/3+((x/39+y/24)%2)*48)%256)) : uint8_t(r);
        }
        for(int y=0;y<H;y++)for(int x=0;x<W;x++){
            std::array<uint8_t,25> win;
            for(int dy=0;dy<5;dy++)for(int dx=0;dx<5;dx++)win[dy*5+dx]=inp[d][(y+dy)*(W+4)+x+dx];
            std::sort(win.begin(),win.end());expected[d][y*W+x]=win[12];
        }
        for(int k=0;k<K;k++)for(int m=0;m<2;m++){
            img[k][m](inp[d].data(),out.data());
            if(out!=expected[d]){std::fprintf(stderr,"incorrect %s %d %d\n",labels[k],m,d);return 2;}
        }
    }
    std::mt19937 ordering(753981);
    std::array<int,4> groups={0,1,2,3};
    std::vector<std::vector<int>> orders[4];
    for(auto &g:orders){
        std::vector<int> perm(K);
        for(int k=0;k<K;k++)perm[k]=k;
        for(int r=0;r<R;r+=K){
            std::shuffle(perm.begin(),perm.end(),ordering);
            for(int j=r;j<std::min(r+K,R);j++){
                g.push_back(perm);std::rotate(perm.begin(),perm.begin()+1,perm.end());
            }
            std::shuffle(g.begin()+r,g.end(),ordering);
        }
    }
    auto warm=Clock::now();
    while(Clock::now()-warm<std::chrono::milliseconds(350))
        for(int k=0;k<K;k++)for(int m=0;m<2;m++)img[k][m](inp[0].data(),out.data());
    std::puts("N,mode,data,round,position,network,ns_per_window");
    for(int r=0;r<R;r++){
        std::shuffle(groups.begin(),groups.end(),ordering);
        for(int group:groups){int d=group%2,m=group/2;
            for(int pos=0;pos<K;pos++){
                int k=orders[group][r][pos], loops=m?1:20;
                auto fn=img[k][m];fn(inp[d].data(),out.data());
                auto start=Clock::now();
                for(int l=0;l<loops;l++)fn(inp[d].data(),out.data());
                auto end=Clock::now();
                if(out!=expected[d])return 2;
                sink+=out[(r*153)%out.size()];
                std::printf("25,%s,%s,%d,%d,%s,%.8f\n",m?"scalar":"avx2",d?"impulse":"uniform",r,pos,labels[k],
                    std::chrono::duration<double,std::nano>(end-start).count()/(W*H*loops));
            }
        }
    }
    std::fprintf(stderr,"verified 2 x %d output pixels per kernel; CPU %u, sink %u\n",W*H,current_cpu(),sink);
}
