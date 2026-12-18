// Binary64 affine enclosures. See method.tex for the error budget.
#include <bit>
#include <cfenv>
#include <cfloat>
#include <cstdint>
#include <limits>
#include <cmath>
#include <cstdlib>
static_assert(FLT_RADIX==2 && DBL_MANT_DIG==53 && FLT_EVAL_METHOD==0);
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
#ifdef __FAST_MATH__
#error "unsafe floating point settings"
#endif
constexpr double charge=0x1p-45, grow=1+0x1p-44, floor_e=0x1p-90;
inline double inflate(double a){return (a+floor_e)*grow;}
// Equivalent to nextafter(x,+inf) on normal arguments away from zero.
// For zeros and tiny numbers use a normal outward bound. Reject infinities.
inline double up(double x){
    if(__builtin_expect(!(std::abs(x)<DBL_MAX),false))std::abort();
    if(__builtin_expect(std::abs(x)<2*DBL_MIN,false))return 2*DBL_MIN;
    uint64_t bits=std::bit_cast<uint64_t>(x);
    return std::bit_cast<double>(bits+(x<0?uint64_t(-1):uint64_t(1)));
}
inline double down(double x){return -up(-x);}
struct A{
    double c,e,l[6];
    A(double v=0): c(v),e(charge*std::abs(v)+floor_e),l{}{}
    A(double x,double y,int i):c((x+y)*.5),e(charge*(std::abs(x)+std::abs(y))+floor_e),l{}{
        l[i]=(y-x)*.5;
    }
    double lin()const{
        return ((std::abs(l[0])+std::abs(l[1]))+(std::abs(l[2])+std::abs(l[3])))+
            (std::abs(l[4])+std::abs(l[5]));
    }
    double rad()const{return (lin()+e)*grow;}
    double lo()const{return down(c-rad());}
    double hi()const{return up(c+rad());}
};
inline A operator+(const A& x,const A& y){
    A z; z.c=x.c+y.c;
    for(int i=0;i<6;i++)z.l[i]=x.l[i]+y.l[i];
    z.e=inflate((x.e+y.e)+charge*(std::abs(z.c)+z.lin()));
    return z;
}
inline A operator-(A x){x.c=-x.c;for(double &v:x.l)v=-v;return x;}
inline A operator-(const A& x,const A& y){return x+(-y);}
inline A operator*(const A& x,const A& y){
    A z; z.c=x.c*y.c;
    for(int i=0;i<6;i++)z.l[i]=x.c*y.l[i]+y.c*x.l[i];
    const double a=std::abs(x.c), b=std::abs(y.c),rx=x.lin()+x.e,ry=y.lin()+y.e;
    z.e=inflate(((a*y.e+b*x.e)+rx*ry)+charge*(a+rx)*(b+ry));
    return z;
}
inline A inv(const A& x){
    const double r=x.rad(),h=std::abs(x.c);
    if(!(h>r))throw Bad{};
    const double t=up(r/h);
    if(!(t<=.90))throw Bad{};
    A z; z.c=1/x.c;
    for(int i=0;i<6;i++)z.l[i]=(-z.c*z.c)*x.l[i];
    z.e=inflate(((x.e+r*t/(1-t))+charge*h)*std::abs(z.c)*std::abs(z.c));
    return z;
}
inline A operator/(const A& x,const A& y){return x*inv(y);}
inline A sq(const A& x){return x*x;}
inline A cb(const A& x){return sq(x)*x;}
