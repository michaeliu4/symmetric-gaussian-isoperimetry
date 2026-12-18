#include "environment.hpp"
static affine_guard::startup check_before_main;

int main(int argc, char** argv) {
    if (argc > 1) {
        if (argv[1][0] == 'o') {
            volatile double x = std::numeric_limits<double>::max();
            volatile double y = x * x;
            (void)y;
        } else if (argv[1][0] == 'i') {
            volatile double zero = 0.;
            volatile double y = zero / zero;
            (void)y;
        } else if (argv[1][0] == 'z') {
            volatile double one = 1., zero = 0.;
            volatile double y = one / zero;
            (void)y;
        } else if (argv[1][0] == 'r') {
            std::fesetround(FE_DOWNWARD);
        }
    }
    return affine_guard::finish(0);
}
