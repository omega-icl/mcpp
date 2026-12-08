// =============================================================================
// LINREL_tangent.cpp
// Cuts of univariate terms whose slope is not bounded at an end of the range:
// sqrt(x), x^p with 0<p<1 and x*log(x) for x in [0,2]. The tangent at x = 0 is
// vertical, and a cut written there had an infinite coefficient and a
// right-hand side that is not a number: no cut is added at such a point
// (PolImg::add_linearization_cut).
//
// For each term: every cut of the polyhedral image is finite, and holds at
// the points (x, f(x)) of the range.
//
// The process exits with code 0 if every test passes, 1 otherwise.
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
#include "polimage.hpp"

static int npass = 0, nfail = 0;
static void
check(bool const ok, std::string const& what)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  (ok ? npass : nfail)++;
}

// Cuts of y = f(x) over [xl,xu]: all finite, and all satisfied by (x, f(x))
template <typename I>
static void
term(std::string const& name, std::function<mc::FFVar(mc::FFVar const&)> F,
     std::function<double(double)> f, double const xl, double const xu)
{
  mc::FFGraph DAG;
  mc::FFVar X(&DAG);
  mc::FFVar Y = F(X);

  mc::PolImg<I> Env;
  mc::PolVar<I> POLX(&Env, X, I(xl, xu)), POLY;
  size_t ncut = 0, nbad = 0, nviol = 0;
  bool thrown = false;
  try
  {
    DAG.eval(1, &Y, &POLY, 1, &X, &POLX);
    Env.generate_cuts(1, &POLY);
    ncut = Env.Cuts().size();
    for (auto const* pcut : Env.Cuts())
    {
      bool finite = std::isfinite(pcut->rhs());
      for (unsigned k = 0; k < pcut->nvar(); ++k)
        if (!std::isfinite(pcut->coef()[k])) finite = false;
      if (!finite)
      {
        ++nbad;
        continue;
      }
      // the cuts of a univariate term are in x and y only
      for (unsigned i = 0; i <= 100; ++i)
      {
        double const x = xl + (xu - xl) * i / 100., y = f(x);
        double lhs = 0.;
        bool known = true;
        for (unsigned k = 0; k < pcut->nvar(); ++k)
        {
          if (pcut->var()[k].id() == POLX.id())
            lhs += pcut->coef()[k] * x;
          else if (pcut->var()[k].id() == POLY.id())
            lhs += pcut->coef()[k] * y;
          else
            known = false;
        }
        if (!known) break;
        double const tol = 1e-9 * (1. + std::fabs(pcut->rhs()));
        if ((pcut->type() == mc::PolCut<I>::EQ &&
             std::fabs(lhs - pcut->rhs()) > tol) ||
            (pcut->type() == mc::PolCut<I>::LE && lhs > pcut->rhs() + tol) ||
            (pcut->type() == mc::PolCut<I>::GE && lhs < pcut->rhs() - tol))
        {
          ++nviol;
          break;
        }
      }
    }
  }
  catch (...)
  {
    thrown = true;
  }
  check(!thrown && ncut > 0 && !nbad && !nviol,
        name + " over [" + std::to_string(xl) + ", " + std::to_string(xu) +
            "]: " + std::to_string(ncut) + " cuts, " + std::to_string(nbad) +
            " not finite, " + std::to_string(nviol) + " violated on the graph" +
            (thrown ? " -- exception" : ""));
}

// The terms, with the interval type I
template <typename I>
static void
terms(std::string const& name)
{
  std::cout << name << std::endl;
  auto const fsqrt  = [](mc::FFVar const& x) { return sqrt(x); };
  auto const fxlog  = [](mc::FFVar const& x) { return xlog(x); };
  auto const fpow6  = [](mc::FFVar const& x) { return pow(x, 0.6); };
  auto const fpow83 = [](mc::FFVar const& x) { return pow(x, 0.83); };
  auto const dsqrt  = [](double x) { return std::sqrt(x); };
  auto const dxlog  = [](double x) { return x > 0. ? x * std::log(x) : 0.; };
  auto const dpow6  = [](double x) { return std::pow(x, 0.6); };
  auto const dpow83 = [](double x) { return std::pow(x, 0.83); };

  // slope not bounded at the lower end
  term<I>("sqrt(x)", fsqrt, dsqrt, 0., 2.);
  term<I>("x*log(x)", fxlog, dxlog, 0., 2.);
  term<I>("x*log(x)", fxlog, dxlog, 0., 0.2);
  term<I>("x^0.6", fpow6, dpow6, 0., 2.);
  term<I>("x^0.83", fpow83, dpow83, 0., 1620.);

  // slope bounded: as before
  term<I>("sqrt(x)", fsqrt, dsqrt, 0.5, 2.);
  term<I>("x*log(x)", fxlog, dxlog, 0.5, 2.);
  term<I>("x^0.6", fpow6, dpow6, 0.5, 2.);
}

int
main()
{
  terms<mc::Interval>("mc::Interval");
#ifdef MC__USE_BOOST
  terms<I_boost>("Boost intervals");
#else
  std::cout << "Boost intervals: skipped, MC++ is built without Boost"
            << std::endl;
#endif

  std::cout << npass << " passed, " << nfail << " failed" << std::endl;
  return nfail ? 1 : 0;
}
