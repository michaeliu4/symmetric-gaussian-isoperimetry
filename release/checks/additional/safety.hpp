#pragma once
#include "environment.hpp"
#include <climits>
#include <cstdio>
#include <cstring>
static affine_guard::startup before_globals;
static long long nsigns=0,smallest=LLONG_MAX;
inline bool positive(long long x) {
    if(x<=0)return false;
    ++nsigns;
    if(x<smallest)smallest=x;
    return true;
}
static FILE *powers;
static long long narrow(__int128 v){
    if(v<LLONG_MIN||v>LLONG_MAX) std::abort();
    return (long long)v;
}
static void decimal(double x,long long t){
    if(!std::isfinite(x)||std::fabs(x*100000000-t)>1.e-5){
        std::fprintf(stderr,"Off-grid decimal %.17g\n",x);
        std::abort();
    }
}
int execute(int,char**);
int main(int argc,char **argv) {
    const char *test=std::getenv("SELFTEST");
    int rc=0;
    if(test){
        volatile double a=1.,zero=0.,big=std::numeric_limits<double>::max();
        volatile double tiny=std::numeric_limits<double>::min(),z=0.;
        if(!std::strcmp("overflow",test))z=big*big;
        else if(!std::strcmp("underflow",test))z=tiny*tiny;
        else if(!std::strcmp("invalid",test))z=zero/zero;
        else if(!std::strcmp("divide",test))z=a/zero;
        else if(!std::strcmp("round",test))std::fesetround(FE_DOWNWARD);
        else return 95;
    }else{
        powers=std::fopen("powers.txt","w");
        if(!powers)return 96;
        rc=execute(argc,argv);
        if(std::fclose(powers))return 97;
    }
    if(std::fetestexcept(FE_UNDERFLOW))return 87;
    if(nsigns)std::fprintf(stderr,"positive=%lld min=%lld\n",nsigns,smallest);
    return affine_guard::finish(rc);
}
