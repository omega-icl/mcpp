// =============================================================================
// LINREL_secant.cpp
// Secant cuts of univariate terms over narrow variable ranges. The secant
// through (xL,yL) and (xU,yU) is the row (xU-xL)·Y - (yU-yL)·X <= b, whose
// coefficients vanish with the range. LP solvers discard the coefficients
// under a threshold (1e-13 in Gurobi, 1e-9 in HiGHS) and scale the rows, so
// that such a row loses one or both of its terms and what is left of it is
// violated by a large amount in the scaled row. PolImg::add_secant_cut
// therefore multiplies the row by a power of two that brings its larger
// coefficient into [0.5,1). For ranges from 1e-3 down to a few units in the
// last place, and for a point, the program checks that
//  - no cut has all its coefficients under 1e-9,
//  - every cut holds at both ends and at the middle of the range,
//  - the cut left by discarding the coefficients under 1e-13 or 1e-9 holds
//    there too, within 1e-6 of its largest remaining coefficient.
//
// The process exits with code 0 if every test passes, 1 otherwise.
// =============================================================================

#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <string>

#include "interval.hpp"
typedef mc::Interval I;
#include "polimage.hpp"
typedef mc::PolVar<I> PV;
typedef mc::PolCut<I> PC;

static int npass = 0, nfail = 0;
static void
check(bool const ok, std::string const& what)
{
  std::cout << (ok ? "  PASS  " : "  FAIL  ") << what << std::endl;
  (ok ? npass : nfail)++;
}

int
main()
{
  struct Term
  {
    std::string name;
    double x0;  // lower end of the range
    mc::FFVar (*dag)(mc::FFVar const&);
    double (*val)(double);
  };
  Term const terms[] = {
      {"sqr", 0.16443166585432709, [](mc::FFVar const& x) { return sqr(x); },
       [](double x) { return x * x; }},
      {"sqr", -0.9863884768509672, [](mc::FFVar const& x) { return sqr(x); },
       [](double x) { return x * x; }},
      {"sqrt", 2.5, [](mc::FFVar const& x) { return sqrt(x); },
       [](double x) { return std::sqrt(x); }},
      {"exp", 1.25, [](mc::FFVar const& x) { return exp(x); },
       [](double x) { return std::exp(x); }},
      {"log", 0.75, [](mc::FFVar const& x) { return log(x); },
       [](double x) { return std::log(x); }},
      {"pow3", 1.5, [](mc::FFVar const& x) { return pow(x, 3); },
       [](double x) { return x * x * x; }},
      {"fabs", 0., [](mc::FFVar const& x) { return fabs(x); },
       [](double x) { return std::fabs(x); }},
  };
  double const eps      = std::numeric_limits<double>::epsilon();
  double const widths[] = {1e-3, 1e-7, 1e-10, 1.45e-13, 1e-15, 4 * eps, 0.};
  double const SMALL[2] = {
      1e-13,
      1e-9};  // thresholds under which Gurobi and HiGHS discard a coefficient

  for (auto const& term : terms)
  {
    unsigned ncuts = 0, nvanish = 0, nviol = 0, nviolcut = 0, nthrown = 0;
    for (double const w : widths)
    {
      // Range of the given width, astride zero for the absolute value
      bool const astride = (term.name == "fabs");
      if (astride && w == 0.) continue;  // a point is not astride zero
      double const xL = (astride ? -0.4 * w : term.x0),
                   xU = (astride ? 0.6 * w : term.x0 + w * std::fabs(term.x0));

      mc::FFGraph DAG;
      mc::FFVar X(&DAG), F = term.dag(X);
      mc::PolImg<I> Env;
      PV POLX(&Env, X, I(xL, xU)), POLF;
      try
      {
        DAG.eval(1, &F, &POLF, 1, &X, &POLX);
        Env.generate_cuts(1, &POLF);
      }
      catch (...)
      {
        ++nthrown;
        continue;
      }

      // Points on the graph of the term: ends and middle of the range
      double const xs[3] = {xL, 0.5 * (xL + xU), xU};
      for (auto const& pCut : Env.Cuts())
      {
        if (pCut->type() != PC::EQ && pCut->type() != PC::LE &&
            pCut->type() != PC::GE)
          continue;
        ++ncuts;
        double amax = 0.;
        for (unsigned k = 0; k < pCut->nvar(); k++)
          amax = std::max(amax, std::fabs(pCut->coef()[k]));
        // The cut of a point range has no coefficients at all: 0 <= 0
        if (amax < SMALL[1] && (amax > 0. || pCut->rhs() != 0.)) ++nvanish;

        for (double const x : xs)
        {
          std::map<PV::t_idVar, double> val;
          val[POLX.id()] = x;
          val[POLF.id()] = term.val(x);
          // With all the coefficients, then without those a solver discards
          for (unsigned cutoff = 0; cutoff < 3; ++cutoff)
          {
            double lhs = 0., scale = std::fabs(pCut->rhs()), akept = 0.;
            for (unsigned k = 0; k < pCut->nvar(); k++)
            {
              double const a = pCut->coef()[k];
              if (cutoff && std::fabs(a) < SMALL[cutoff - 1]) continue;
              lhs += a * val.at(pCut->var()[k].id());
              scale += std::fabs(a * val.at(pCut->var()[k].id()));
              akept = std::max(akept, std::fabs(a));
            }
            // Rounding of the cut and of the point; for what a solver keeps of
            // the cut, its feasibility tolerance in the row scaled to a largest
            // coefficient of one
            double const tol =
                (cutoff ? 1e-6 * (akept > 0. ? akept : std::fabs(pCut->rhs()))
                        : 64 * eps * scale);
            bool const viol =
                (pCut->type() == PC::EQ   ? std::fabs(lhs - pCut->rhs()) > tol
                 : pCut->type() == PC::LE ? lhs > pCut->rhs() + tol
                                          : lhs < pCut->rhs() - tol);
            if (viol) ++(cutoff ? nviolcut : nviol);
          }
        }
      }
    }
    std::string const id =
        term.name + " from " + std::to_string(term.x0) + ": ";
    check(!nthrown && ncuts > 0,
          id + std::to_string(ncuts) +
              " cuts over ranges of width 1e-3 to a point");
    check(!nvanish, id + std::to_string(nvanish) +
                        " cuts with all coefficients under 1e-9");
    check(!nviol, id + std::to_string(nviol) +
                      " cuts violated on the graph of the term");
    check(!nviolcut, id + std::to_string(nviolcut) +
                         " cuts violated once the coefficients under 1e-13 or "
                         "1e-9 are discarded");
  }

  std::cout << npass << " passed, " << nfail << " failed" << std::endl;
  return nfail ? 1 : 0;
}
