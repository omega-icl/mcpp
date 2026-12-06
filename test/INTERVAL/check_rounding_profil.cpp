// Does PROFIL/BIAS leave the floating-point rounding mode changed after an
// interval operation? The rest of a program (LP and NLP solvers, printing)
// then runs in that mode. Prints the mode at the start and after a few
// operations; "to nearest" throughout means there is nothing to do.
//
// Build, with the paths of this installation:
//   g++ -O2 check_rounding_profil.cpp -I/opt/Profil-2.0.8/include \
//       -L/opt/Profil-2.0.8/lib -lProfilPackages -lProfil -lBias -llr \
//       -o check_rounding_profil
#include <cfenv>
#include <iomanip>
#include <iostream>

#include <Functions.h>
#include <Interval.h>

static const char*
mode()
{
  switch (std::fegetround())
  {
    case FE_TONEAREST:
      return "to nearest";
    case FE_UPWARD:
      return "UPWARD";
    case FE_DOWNWARD:
      return "DOWNWARD";
    case FE_TOWARDZERO:
      return "TOWARD ZERO";
    default:
      return "unknown";
  }
}

int
main()
{
  int nchanged = 0;
  auto report  = [&](const char* what)
  {
    if (std::fegetround() != FE_TONEAREST) ++nchanged;
    std::cout << std::left << std::setw(28) << what << mode() << std::endl;
    std::fesetround(FE_TONEAREST);  // each operation is tested on its own
  };

  report("at the start");
  volatile double a = 1., b = 3.;
  INTERVAL x(a, b), y(0.1, 0.2), z;
  z = x + y;
  report("after x + y");
  z = x * y;
  report("after x * y");
  z = x / y;
  report("after x / y");
  z = Exp(x);
  report("after Exp(x)");
  z = Sqrt(x);
  report("after Sqrt(x)");
  z = Tanh(INTERVAL(0.5));
  report("after Tanh(point)");
  z = Hull(x, y);
  report("after Hull(x,y)");

  // What a later computation sees if the mode is left as it is
  z = x * y;
  std::cout << "1/3 after x * y, mode kept:  " << std::setprecision(17)
            << a / b << "  (to nearest: 0.33333333333333331)" << std::endl;
  std::fesetround(FE_TONEAREST);

  std::cout << (nchanged ? "ROUNDING MODE LEFT CHANGED by "
                         : "rounding mode restored by all ")
            << (nchanged ? std::to_string(nchanged) + " operation(s)"
                         : std::string("operations"))
            << std::endl;
  return nchanged;
}
