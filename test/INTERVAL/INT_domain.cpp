// =============================================================================
// INT_domain.cpp
// Functions with a restricted domain -- inverse, square root, logarithm,
// x*log(x), real and negative powers, tangent, inverse sine and cosine,
// logarithmic mean -- on ranges inside, at the edge of, across and outside
// their domain, for mc::Interval and for the Boost intervals.
//
// The rule, the same for the two types: a range that is not within the domain
// of the function is refused with an exception. The end points follow the
// domain of each function: zero is accepted by the square root, x*log(x) and a
// positive real power, not by the logarithm, the inverse or the other powers.
//
// The process exits with code 0 if every test passes, 1 otherwise; the tests
// of the Boost intervals are skipped in a build without Boost.
// =============================================================================

#include <cmath>
#include <functional>
#include <iostream>
#include <string>

#include "interval.hpp"
#ifdef MC__USE_BOOST
#include "mcboost.hpp"
typedef boost::numeric::interval_lib::save_state<
    boost::numeric::interval_lib::rounded_transc_opp<double>>
    T_boost_round;
typedef boost::numeric::interval_lib::checking_base<double> T_boost_check;
typedef boost::numeric::interval_lib::policies<T_boost_round, T_boost_check>
    T_boost_policy;
typedef boost::numeric::interval<double, T_boost_policy> I_boost;
#endif

static int npass = 0, nfail = 0;
static void
check(bool const ok, std::string const& what)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  (ok ? npass : nfail)++;
}

// f() is the range [l,u], and no more than tol beyond
template <typename I>
static void
value(std::string const& what, std::function<I()> const& f, double const l,
      double const u, double const tol = 1e-12)
{
  try
  {
    I const x       = f();
    double const xl = mc::Op<I>::l(x), xu = mc::Op<I>::u(x);
    check(xl <= l + 1e-15 && xl >= l - tol && xu >= u - 1e-15 && xu <= u + tol,
          what + " = [" + std::to_string(xl) + ", " + std::to_string(xu) + "]");
  }
  catch (...)
  {
    check(false, what + ": exception for a range within the domain");
  }
}

// f() is refused with an exception
template <typename I>
static void
refused(std::string const& what, std::function<I()> const& f)
{
  try
  {
    I const x = f();
    check(false, what + " = [" + std::to_string(mc::Op<I>::l(x)) + ", " +
                     std::to_string(mc::Op<I>::u(x)) + "]: not refused");
  }
  catch (...)
  {
    check(true, what + ": refused");
  }
}

template <typename I>
static void
domain(std::string const& name)
{
  using mc::Op;
  std::cout << name << std::endl;
  double const e = std::exp(1.), pi = 3.14159265358979323846;

  // inverse
  value<I>("inv([0.5,2])", []() { return Op<I>::inv(I(0.5, 2.)); }, 0.5, 2.);
  refused<I>("inv([-1,1])", []() { return Op<I>::inv(I(-1., 1.)); });
  refused<I>("inv([0,1])", []() { return Op<I>::inv(I(0., 1.)); });

  // square root: zero is in the domain
  value<I>("sqrt([0,4])", []() { return Op<I>::sqrt(I(0., 4.)); }, 0., 2.);
  value<I>("sqrt([0,0])", []() { return Op<I>::sqrt(I(0.)); }, 0., 0.);
  refused<I>("sqrt([-1,4])", []() { return Op<I>::sqrt(I(-1., 4.)); });
  refused<I>("sqrt([-1e-12,0])", []() { return Op<I>::sqrt(I(-1e-12, 0.)); });
  refused<I>("sqrt([-2,-1])", []() { return Op<I>::sqrt(I(-2., -1.)); });

  // logarithm: zero is not in the domain
  value<I>(
      "log([0.5,2])", []() { return Op<I>::log(I(0.5, 2.)); }, std::log(0.5),
      std::log(2.));
  refused<I>("log([0,2])", []() { return Op<I>::log(I(0., 2.)); });
  refused<I>("log([-1,2])", []() { return Op<I>::log(I(-1., 2.)); });
  refused<I>("log([-2,-1])", []() { return Op<I>::log(I(-2., -1.)); });

  // x*log(x): zero is in the domain, with value 0
  value<I>("xlog([0,0])", []() { return Op<I>::xlog(I(0.)); }, 0., 0.);
  value<I>(
      "xlog([0,0.1])", []() { return Op<I>::xlog(I(0., 0.1)); },
      0.1 * std::log(0.1), 0.);
  value<I>(
      "xlog([0,2])", []() { return Op<I>::xlog(I(0., 2.)); }, -1. / e,
      2. * std::log(2.));
  value<I>(
      "xlog([0.5,2])", []() { return Op<I>::xlog(I(0.5, 2.)); },
      0.5 * std::log(0.5), 2. * std::log(2.));
  refused<I>("xlog([-1e-12,0.1])",
             []() { return Op<I>::xlog(I(-1e-12, 0.1)); });
  refused<I>("xlog([-2,-1])", []() { return Op<I>::xlog(I(-2., -1.)); });

  // real power, positive exponent: zero is in the domain, with value 0
  value<I>(
      "pow([0,0], 0.83)", []() { return Op<I>::pow(I(0.), 0.83); }, 0., 0.);
  value<I>(
      "pow([0,2], 0.83)", []() { return Op<I>::pow(I(0., 2.), 0.83); }, 0.,
      std::pow(2., 0.83));
  value<I>(
      "pow([0,0.5], 0.83)", []() { return Op<I>::pow(I(0., 0.5), 0.83); }, 0.,
      std::pow(0.5, 0.83));
  value<I>(
      "pow([0.5,2], 0.83)", []() { return Op<I>::pow(I(0.5, 2.), 0.83); },
      std::pow(0.5, 0.83), std::pow(2., 0.83));
  refused<I>("pow([-1e-12,0], 0.83)",
             []() { return Op<I>::pow(I(-1e-12, 0.), 0.83); });
  refused<I>("pow([-1,2], 0.83)",
             []() { return Op<I>::pow(I(-1., 2.), 0.83); });
  refused<I>("pow([-2,-1], 0.83)",
             []() { return Op<I>::pow(I(-2., -1.), 0.83); });

  // real power, other exponents: zero is not in the domain
  value<I>(
      "pow([0.5,2], -0.5)", []() { return Op<I>::pow(I(0.5, 2.), -0.5); },
      std::pow(2., -0.5), std::pow(0.5, -0.5));
  value<I>(
      "pow([1,2], 0.)", []() { return Op<I>::pow(I(1., 2.), 0.); }, 1., 1.);
  refused<I>("pow([0,2], -0.5)", []() { return Op<I>::pow(I(0., 2.), -0.5); });
  refused<I>("pow([0,0], -0.5)", []() { return Op<I>::pow(I(0.), -0.5); });
  refused<I>("pow([0,2], 0.)", []() { return Op<I>::pow(I(0., 2.), 0.); });

  // power with a range as exponent
  value<I>(
      "pow([0,0], [0.5,2])", []() { return Op<I>::pow(I(0.), I(0.5, 2.)); }, 0.,
      0.);
  value<I>(
      "pow([0,2], [0.5,2])", []() { return Op<I>::pow(I(0., 2.), I(0.5, 2.)); },
      0., 4.);
  value<I>(
      "pow([0,0.5], [0.5,2])",
      []() { return Op<I>::pow(I(0., 0.5), I(0.5, 2.)); }, 0., std::sqrt(0.5));
  refused<I>("pow([-1,2], [0.5,2])",
             []() { return Op<I>::pow(I(-1., 2.), I(0.5, 2.)); });
  refused<I>("pow([0,2], [-1,2])",
             []() { return Op<I>::pow(I(0., 2.), I(-1., 2.)); });

  // power of a number
  value<I>(
      "pow(2., [-1,2])", []() { return Op<I>::pow(2., I(-1., 2.)); }, 0.5, 4.);
  value<I>(
      "pow(0., [0.5,2])", []() { return Op<I>::pow(0., I(0.5, 2.)); }, 0., 0.);
  refused<I>("pow(0., [-1,2])", []() { return Op<I>::pow(0., I(-1., 2.)); });
  refused<I>("pow(-2., [0.5,2])", []() { return Op<I>::pow(-2., I(0.5, 2.)); });

  // negative integer power
  value<I>(
      "pow([1,2], -2)", []() { return Op<I>::pow(I(1., 2.), -2); }, 0.25, 1.);
  refused<I>("pow([-1,2], -2)", []() { return Op<I>::pow(I(-1., 2.), -2); });
  refused<I>("pow([0,2], -1)", []() { return Op<I>::pow(I(0., 2.), -1); });

  // tangent, inverse sine and cosine
  value<I>(
      "tan([0,1])", []() { return Op<I>::tan(I(0., 1.)); }, 0., std::tan(1.));
  refused<I>("tan([1,2])", []() { return Op<I>::tan(I(1., 2.)); });
  value<I>(
      "asin([-1,1])", []() { return Op<I>::asin(I(-1., 1.)); }, -pi / 2.,
      pi / 2.);
  refused<I>("asin([-2,0.5])", []() { return Op<I>::asin(I(-2., 0.5)); });
  value<I>("acos([-1,1])", []() { return Op<I>::acos(I(-1., 1.)); }, 0., pi);
  refused<I>("acos([0.5,2])", []() { return Op<I>::acos(I(0.5, 2.)); });
  refused<I>("acos([2,3])", []() { return Op<I>::acos(I(2., 3.)); });

  // logarithmic mean and its reciprocal
  value<I>(
      "lmtd([1,2], [1,3])", []() { return Op<I>::lmtd(I(1., 2.), I(1., 3.)); },
      1., 1. / std::log(1.5), 1e-9);
  refused<I>("lmtd([0,1], [1,2])",
             []() { return Op<I>::lmtd(I(0., 1.), I(1., 2.)); });
  refused<I>("rlmtd([0,1], [1,2])",
             []() { return Op<I>::rlmtd(I(0., 1.), I(1., 2.)); });

  // Enclosure of sampled values over ranges that start at zero
  bool encl = true;
  try
  {
    for (double const u : {0.05, 0.3, 1., 3.})
    {
      I const X(0., u), P = Op<I>::pow(X, 0.6), Q = Op<I>::xlog(X);
      for (unsigned k = 0; k <= 200; ++k)
      {
        double const x = u * k / 200., px = std::pow(x, 0.6),
                     qx = x > 0. ? x * std::log(x) : 0.;
        if (!(Op<I>::l(P) <= px + 1e-15 && px <= Op<I>::u(P) + 1e-15 &&
              Op<I>::l(Q) <= qx + 1e-15 && qx <= Op<I>::u(Q) + 1e-15))
          encl = false;
      }
    }
  }
  catch (...)
  {
    encl = false;
  }
  check(encl,
        "x^0.6 and x*log(x) sampled over [0,u], u = 0.05, 0.3, 1, 3: "
        "enclosed");
}

int
main()
{
  domain<mc::Interval>("mc::Interval");
#ifdef MC__USE_BOOST
  domain<I_boost>("Boost intervals");
#else
  std::cout << "Boost intervals: skipped, MC++ is built without Boost"
            << std::endl;
#endif

  std::cout << npass << " passed, " << nfail << " failed" << std::endl;
  return nfail ? 1 : 0;
}
