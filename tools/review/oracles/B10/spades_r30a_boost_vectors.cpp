#include <boost/math/special_functions/zeta.hpp>
#include <boost/math/special_functions/erf.hpp>
#include <boost/math/distributions/skew_normal.hpp>
#include <cstdio>
#include <cstring>
#include <cstdint>
static unsigned long long b(double d){uint64_t u; memcpy(&u,&d,8); return u;}
int main(){
 double e[]={-3.2,-1.7,-0.3,1e-12,0.25,0.51929918258418262,1.2,2.5478484259675493,3.3544286321170764,4.0666258063011922,5.4388479624124475,15.718967200032887,24.951580432593623,30.0,-7.0};
 for(double x:e) printf("erfc %016llx %016llx\n",b(x),b(boost::math::erfc(x)));
 double z[]={2.5,3.2743862584579668,3.2478118721618374,4.0,4.4125085409788927,7.2479122882932012,9.5404740905112,14.5,20.25,40.5,57.0,1000000.5,1e22};
 for(double s:z) printf("zeta %016llx %016llx\n",b(s),b(boost::math::zeta(s)));
 double p[][4]={{1,3,4.4478,0},{5,11,9.38,-0.55},{50,10.126645355544353,12.949111106642109,-4.7136318728856894},{71,67.738167367753661,9.5574936523369942,-2.554812504702626},{12,4,2.31,39306325954.1},{3,12,3,2.5}};
 for(auto&r:p){boost::math::skew_normal d(r[1],r[2],r[3]); printf("pdf %016llx %016llx %016llx %016llx %016llx\n",b(r[0]),b(r[1]),b(r[2]),b(r[3]),b(boost::math::pdf(d,r[0])));}
}
