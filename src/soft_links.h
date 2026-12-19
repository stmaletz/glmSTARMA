/*
-----------------------------------------------------------------------------
    File: soft_links.h
    Purpose: Implement numerically stable softplus and softclipping links
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#ifndef GLMSTARMA_SOFT_LINKS_H
#define GLMSTARMA_SOFT_LINKS_H

#include <algorithm>
#include <cmath>
#include <limits>

namespace soft_links {
    inline constexpr double epsilon = std::numeric_limits<double>::epsilon();
    inline const double log_min_normal = std::log(std::numeric_limits<double>::min());

    // Purpose
    //   Evaluate the logistic function with an overflow-safe exponential.
    // Called by
    //   - The inverse-link slopes for softplus and softclipping.
    inline double logistic(double x)
    {
        const double tail = std::exp(-std::abs(x));
        return x >= 0.0 ? 1.0 / (1.0 + tail) : tail / (1.0 + tail);
    }

    // Purpose
    //   Evaluate scale * (1 - exp(-width / scale)) while retaining tiny widths.
    // Called by
    //   - softclipping_left_mean() and softclipping_link() for bounded-interval calculations.
    inline double scaled_gap(double width, double scale)
    {
        const double ratio = width / scale;
        return ratio < epsilon ? width : -scale * std::expm1(-ratio);
    }

    // Purpose
    //   Evaluate log(1 - exp(-width / scale)) for a positive smoothing scale.
    // Called by
    //   - softplus_link() and softclipping_link() when mapping a mean back to the link scale.
    inline double log_gap(double width, double scale)
    {
        const double ratio = width / scale;
        if (ratio < epsilon) return std::log(width) - std::log(scale);
        return ratio > 1.0 ? std::log1p(-std::exp(-ratio)) : std::log(-std::expm1(-ratio));
    }

    // Convert link value `x` to a positive mean via softplus at smoothing `scale`.
    inline double softplus_mean(double x, double scale)
    {
        const double tail = -std::abs(x) / scale;
        if (x < 0.0 && tail < log_min_normal) {
            return std::exp(std::log(scale) + tail);
        }
        return std::max(x, 0.0) + scale * std::log1p(std::exp(tail));
    }

    // Convert a positive `mean` back to a softplus link value at smoothing `scale`.
    inline double softplus_link(double mean, double scale)
    {
        return mean + scale * log_gap(mean, scale);
    }

    // Purpose
    //   Evaluate the difference of the two softplus terms on the left half.
    // Called by
    //   - softclipping_mean() after choosing the side of the midpoint.
    // Inputs and requirements
    //   - x is at most 0.5. scale controls smoothing and size is the number of trials.
    inline double softclipping_left_mean(double x, double scale, double size)
    {
        const double anchor = std::max(x, 0.0);
        const double tail = -std::abs(x) / scale;
        const double gap = scaled_gap(1.0 - 2.0 * anchor, scale);
        if (x < 0.0 && tail < log_min_normal) {
            return std::exp(tail + std::log(gap) + std::log(size));
        }
        const double difference = std::exp(tail) * gap / (1.0 + std::exp((x - 1.0) / scale));
        const double ratio = difference / scale;
        const double correction = ratio < epsilon ? difference : scale * std::log1p(ratio);
        return size * (anchor + correction);
    }

    // Convert link value `x` to an expected count via softclipping.
    // `scale` controls smoothing and `size` sets the upper bound.
    inline double softclipping_mean(double x, double scale, double size = 1.0)
    {
        return x > 0.5 ? size - softclipping_left_mean(1.0 - x, scale, size) :
                         softclipping_left_mean(x, scale, size);
    }

    // Convert an expected count `mean` to its softclipping link value.
    // `scale` controls smoothing and `size` is the trial count.
    inline double softclipping_link(double mean, double scale, double size)
    {
        if (!(mean >= 0.0 && mean <= size)) return std::numeric_limits<double>::quiet_NaN();
        const bool reflect = mean > size / 2.0;
        const double lower = reflect ? size - mean : mean;
        const double p = lower / size;
        double log_ratio;
        if (p < std::numeric_limits<double>::min() && lower > 0.0) {
            // Work in log space when dividing by the trial count can underflow.
            const double log_scaled = std::log(lower) - std::log(size) - std::log(scale);
            const double scaled = std::exp(log_scaled);
            const double log_lower_gap = scaled < epsilon ? log_scaled :
                                                        std::log(-std::expm1(-scaled));
            log_ratio = log_lower_gap - log_gap(1.0 - p, scale);
        } else {
            const double difference = std::exp(-p / scale) * scaled_gap(1.0 - 2.0 * p, scale);
            const double ratio = difference / scaled_gap(p, scale);
            log_ratio = std::isfinite(ratio) ? -std::log1p(ratio) :
                                              log_gap(p, scale) - log_gap(1.0 - p, scale);
        }
        const double link = p + scale * log_ratio;
        return reflect ? 1.0 - link : link;
    }

    // Differentiate the softclipping expected count with respect to link value `x`.
    // `scale` controls smoothing and `size` is the trial count.
    inline double softclipping_derivative(double x, double scale, double size = 1.0)
    {
        const double left = x > 0.5 ? 1.0 - x : x;
        const double scaled = left / scale;
        const double gap = -std::expm1(-1.0 / scale);
        if (scaled < log_min_normal) {
            return std::exp(scaled + std::log(gap) + std::log(size));
        }
        // Factor logistic(a) - logistic(b) into nonnegative terms.
        return (size * gap) * logistic(scaled) * logistic((1.0 - left) / scale);
    }
}

#endif
