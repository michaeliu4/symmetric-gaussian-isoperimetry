#include <cfenv>
#include <cfloat>
#include <iostream>
#include <iomanip>
#include <cstdlib>
#include <cstring>
#pragma STDC FENV_ACCESS ON
constexpr int dangerous=FE_UNDERFLOW|FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO;
inline bool original_env(){
    return std::fegetround()==FE_TONEAREST && std::fetestexcept(dangerous)==0;
}
int main(int argc,char** argv){
    if(!original_env())return 97; // includes static initialization
    volatile double a=DBL_MIN,b=.5,one=1.,zero=0.;
    volatile double sub=a*b;
    if(!(sub>0 && sub*2==a))return 98;
    const char* test=std::getenv("DIRECTED_SELFTEST");
    int result=0;
    if(test){
        volatile double huge=DBL_MAX,tiny=0.;
        if(!std::strcmp(test,"overflow"))tiny=huge*huge;
        else if(!std::strcmp(test,"underflow"))tiny=a*a;
        else if(!std::strcmp(test,"invalid"))tiny=zero/zero;
        else if(!std::strcmp(test,"divide"))tiny=one/zero;
        else return 96;
    }else result=execute(argc,argv);
    if(!original_env())return 99;
    std::cerr<<"nearest gradual flags=0";
#ifdef AFFINE_MONITOR
    std::cerr<<" checks="<<accepted_psd<<" min_det="<<std::hexfloat<<(accepted_psd?min_det:0.)
             <<" min_c="<<(accepted_psd?min_c:0.);
#endif
    std::cerr<<'\n';
    return result;
}
