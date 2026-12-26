#ifndef NORMAL_ABOVE_HPP
#define NORMAL_ABOVE_HPP

#include <cmath>
#include <random>

namespace stan4bart {

/// \brief Draws a standard normal given that it is above a bound.
///
/// Rejection from the normal itself where that keeps about a third of its
/// proposals or more, and past there from Robert's (1995) shifted exponential
/// of the best rate, which keeps over three quarters. The object holds the
/// second normal of each pair its generator makes, so one object serves a run
/// of draws.
class NormalAbove {
public:
  /// One draw above \p lower, which must be finite.
  template <class RNG>
  double operator()(double lower, RNG& rng) {
    double x;
    if (lower < 0.45) {
      do x = normal_(rng); while (x <= lower);
      return x;
    }
    // hypot, as the square of a large bound overflows
    const double rate = 0.5 * lower + 0.5 * std::hypot(lower, 2.0);
    double gap;
    do {
      x = lower + exponential_(rng) / rate;
      gap = x - rate;
    } while (exponential_(rng) < 0.5 * gap * gap);
    return x;
  }

private:
  std::normal_distribution<double> normal_;
  std::exponential_distribution<double> exponential_;
};

}  // namespace stan4bart

#endif  // NORMAL_ABOVE_HPP
