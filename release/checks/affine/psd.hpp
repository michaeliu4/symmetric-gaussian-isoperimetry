static long long accepted_psd=0;
static double min_det=DBL_MAX,min_c=DBL_MAX;
inline bool psd(M X){
    const double c=X.c.lo();
    if(!(c>0))return false;
    const A y=X.b.c/X.c.c;
    const A f=X.a-y*(2*X.b-y*X.c),z=X.b-y*X.c;
    const double v=std::max(z.hi(),-z.lo());
    const double lhs=down(f.lo()*c),rhs=up(v*v);
    if(!(lhs>rhs))return false;
    min_det=std::min(min_det,down(lhs-rhs));
    min_c=std::min(min_c,c);
    ++accepted_psd;
    return true;
}
