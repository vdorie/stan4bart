#ifndef SLICE_DRAW_HPP
#define SLICE_DRAW_HPP

/// \file slice_draw.hpp
/// \brief A draw of one number by slice sampling.

#include <cmath>
#include <random>

namespace stan4bart {

/// \brief One draw by Neal's (2003) slice sampler, stepping out and shrinking,
///        from the density whose log, up to a constant, is \p logDensity.
///
/// The draw keeps that distribution whatever the density's shape. It asks that
/// \p width not depend on \p x0: the interval that width seeds is what makes the
/// draw reversible. A \p logDensity of NaN or minus infinity counts as a density
/// of 0, so that one whose terms overflow in the tails needs no guard of its
/// own; it may not be plus infinity.
///
/// \param x0 the current value; returned as it is, with nothing drawn, where
///        the density there is 0.
/// \param width the interval's first length, a few of the distribution's sds
///        for the fewest evaluations.
template <class F, class RNG>
double sliceDraw(const F& logDensity, double x0, double width, RNG& rng) {
  const double logp0 = logDensity(x0);
  if (!std::isfinite(logp0)) return x0;

  std::uniform_real_distribution<double> unif(0.0, 1.0);
  std::exponential_distribution<double> expo(1.0);
  const double level = logp0 - expo(rng);

  // Figure 3: a window of the given width placed uniformly around x0, stepped
  // out at most m times with the budget split at random between the two sides.
  const int m = 64;
  double lo = x0 - width * unif(rng);
  double hi = lo + width;
  int left = static_cast<int>(m * unif(rng));
  int right = m - 1 - left;
  while (left > 0 && logDensity(lo) > level) { lo -= width; --left; }
  while (right > 0 && logDensity(hi) > level) { hi += width; --right; }

  // Figure 5: shrink until a point clears the slice, each rejection replacing
  // the endpoint on its own side of x0 so that x0 stays inside the interval.
  for (int iter = 0; iter < 200; ++iter) {
    const double x = lo + unif(rng) * (hi - lo);
    if (logDensity(x) > level) return x;
    if (x < x0) lo = x; else hi = x;
  }
  return x0;  // the interval underflowed to a point; stay put
}

}  // namespace stan4bart

#endif  // SLICE_DRAW_HPP
