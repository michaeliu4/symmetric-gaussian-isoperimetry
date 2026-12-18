// Small independent probes for the exact-dyadic comparison in dyadic.py.
#include <iostream>
#include <cstdlib>
#include <csignal>
#include <cstring>
#include <iomanip>
#include <algorithm>
#include <limits>
struct Bad{};
#include "directed.hpp"
struct M{A a,b,c;};
#define AFFINE_MONITOR 1
#include "psd.hpp"
static void report(const A &x) {
    std::cout << x.c << ' ' << x.e;
    for (double v:x.l) std::cout << ' ' << v;
    std::cout << ' ' << x.rad() << ' ' << x.lo() << ' ' << x.hi() << '\n';
}
static double read_double() {
    std::string str;
    if(!(std::cin>>str)) std::exit(91);
    return std::strtod(str.c_str(), nullptr);
}
static A read_affine(){
    A x;
    x.c=read_double();
    x.e=read_double();
    for (double &v:x.l) v=read_double();
    return x;
}
static void on_reject(int){std::_Exit(88);}
int execute(int argc, char **argv) {
    if(argc==2){
        std::signal(SIGABRT,on_reject);
        std::cout << up(std::strtod(argv[1], nullptr)) << '\n';
        return 89;
    }
    std::cout << std::hexfloat;
    std::string cmd;
    while (std::cin>>cmd){
        if(cmd=="out"){
            const double x=read_double();
            std::cout << down(x) << ' ' << up(x) << '\n';
        }else if(cmd=="box"){
            const double x=read_double(), y=read_double();
            int k; std::cin>>k;
            report(A(x,y,k));
        }else if(cmd=="ops"){
            const A x=read_affine(), y=read_affine();
            report(x+y);report(x-y);report(x*y);
            try{report(inv(x));}catch(const Bad&){std::cout<<"skip\n";}
        }else if(cmd=="matrix"){
            const A x=read_affine(), y=read_affine(), z=read_affine();
            min_det=min_c=DBL_MAX;
            bool ok=psd(M{x,y,z});
            std::cout<<ok<<' '<<min_det<<' '<<min_c<<'\n';
        }else return 90;
    }
    return 0;
}
#include "monitor.hpp"
