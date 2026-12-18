#include "../../../guard/environment.hpp"
static affine_guard::startup check_before_certificate_globals;
#define main affine_certificate_main
#include "../../../midhigh/large16/R200-large.cpp"
#undef main
int main(int argc, char** argv) {
  int status = affine_certificate_main(argc, argv);
  return affine_guard::finish(status);
}
