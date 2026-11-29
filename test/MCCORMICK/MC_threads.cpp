// McCormick relaxations computed by several threads at once. Each thread
// relaxes univariate functions that have a convex and a concave envelope --
// tanh, erf, atan, sinh, odd powers, cos, sin, tan, asin, the step function
// -- on ranges and at points of its own, and compares the relaxations and
// their subgradients with those computed beforehand by one thread alone.
// A difference is a relaxation that another thread has changed. The program
// returns the number of functions with a difference; it needs two cores or
// more to find any.
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <thread>
#include <vector>

#include "interval.hpp"
#include "mccormick.hpp"

typedef mc::Interval I;
typedef mc::McCormick<I> MC;

struct Case
{
  double xL, xU, x;             // range and point
  double cv, cc, cvsub, ccsub;  // relaxations and subgradients, one thread
};

template <typename F>
int
check(const char* name, F f, double const lo, double const hi,
      unsigned const nthreads, unsigned const ncase, unsigned const nrep)
{
  // Ranges and points of each thread, with their relaxations
  std::vector<std::vector<Case>> cases(nthreads);
  for (unsigned t = 0; t < nthreads; ++t)
  {
    std::mt19937 gen(100 + t);
    std::uniform_real_distribution<double> U(lo, hi), V(0., 1.);
    for (unsigned k = 0; k < ncase; ++k)
    {
      double a = U(gen), b = U(gen);
      if (a > b) std::swap(a, b);
      Case c{a, b, a + V(gen) * (b - a), 0., 0., 0., 0.};
      MC X(I(c.xL, c.xU), c.x);
      X.sub(1, 0);
      MC Y = f(X);
      c.cv = Y.cv(), c.cc = Y.cc();
      c.cvsub = Y.cvsub(0), c.ccsub = Y.ccsub(0);
      cases[t].push_back(c);
    }
  }

  // The same relaxations, by all the threads together
  std::atomic<unsigned long> ndiff{0}, ntot{0};
  std::vector<std::thread> threads;
  for (unsigned t = 0; t < nthreads; ++t)
    threads.emplace_back(
        [&, t]
        {
          unsigned long diff = 0, tot = 0;
          for (unsigned r = 0; r < nrep; ++r)
            for (auto const& c : cases[t])
            {
              MC X(I(c.xL, c.xU), c.x);
              X.sub(1, 0);
              MC Y = f(X);
              if (Y.cv() != c.cv || Y.cc() != c.cc || Y.cvsub(0) != c.cvsub ||
                  Y.ccsub(0) != c.ccsub)
                ++diff;
              ++tot;
            }
          ndiff += diff;
          ntot += tot;
        });
  for (auto& t : threads) t.join();

  std::cout << (ndiff ? "  FAILED  " : "  ok      ") << name << ": " << ndiff
            << " of " << ntot
            << " relaxations differ from those of one thread alone"
            << std::endl;
  return ndiff ? 1 : 0;
}

int
main(int argc, char** argv)
{
  unsigned const ncores   = std::thread::hardware_concurrency();
  unsigned const nthreads = argc > 1
                                ? std::atoi(argv[1])
                                : (ncores > 8 ? 8 : (ncores > 2 ? ncores : 2));
  unsigned const nrep     = argc > 2 ? std::atoi(argv[2]) : 500;
  std::cout << "McCormick relaxations on " << nthreads << " threads (" << ncores
            << " cores)" << std::endl;

  int nfail = 0;
  nfail += check(
      "tanh ", [](MC const& x) { return tanh(x); }, -3., 3., nthreads, 1000,
      nrep);
  nfail += check(
      "erf  ", [](MC const& x) { return erf(x); }, -3., 3., nthreads, 1000,
      nrep);
  nfail += check(
      "atan ", [](MC const& x) { return atan(x); }, -3., 3., nthreads, 1000,
      nrep);
  nfail += check(
      "sinh ", [](MC const& x) { return sinh(x); }, -3., 3., nthreads, 1000,
      nrep);
  nfail += check(
      "x^3  ", [](MC const& x) { return pow(x, 3); }, -3., 3., nthreads, 1000,
      nrep);
  nfail += check(
      "cos  ", [](MC const& x) { return cos(x); }, -3., 3., nthreads, 1000,
      nrep);
  nfail += check(
      "sin  ", [](MC const& x) { return sin(x); }, -3., 3., nthreads, 1000,
      nrep);
  nfail += check(
      "tan  ", [](MC const& x) { return tan(x); }, -1.4, 1.4, nthreads, 1000,
      nrep);
  nfail += check(
      "asin ", [](MC const& x) { return asin(x); }, -0.99, 0.99, nthreads, 1000,
      nrep);
  nfail += check(
      "fstep", [](MC const& x) { return fstep(x); }, -3., 3., nthreads, 1000,
      nrep);

  std::cout << (nfail ? "FAILED" : "PASSED") << std::endl;
  return nfail;
}
