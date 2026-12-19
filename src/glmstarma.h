/*
-----------------------------------------------------------------------------
    File: glmstarma.h
    Purpose: Gather common native declarations and matrix safety checks
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#ifndef GLMSTARMA_H
#define GLMSTARMA_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <limits>
#include <list>
#include <memory>
#include <RcppArmadillo.h>

// Check for an R user interrupt at periodic values of loop counter `step`.
inline void check_interrupt_periodically(arma::uword step)
{
    if (step != 0 && step % 1024 == 0) {
        Rcpp::checkUserInterrupt();
    }
}

// Add dimensions `first` and `second` within the supported range.
// `name` identifies the dimension in an error message.
inline unsigned int checked_dimension_sum(std::uintmax_t first, std::uintmax_t second, const char* name)
{
    constexpr auto limit = static_cast<std::uintmax_t>(std::numeric_limits<int>::max());
    if(first > limit || second > limit - first) {
        Rcpp::stop("%s exceeds the maximum R matrix dimension.", name);
    }
    return static_cast<unsigned int>(first + second);
}

// Check that a matrix with `rows` rows and `cols` columns has a representable element count.
// `name` identifies the matrix in an error message.
inline arma::uword checked_matrix_elements(std::uintmax_t rows, std::uintmax_t cols, const char* name)
{
    constexpr auto dimension_limit = static_cast<std::uintmax_t>(std::numeric_limits<int>::max());
    constexpr auto element_limit = std::min({
        static_cast<std::uintmax_t>(R_XLEN_T_MAX),
        static_cast<std::uintmax_t>(std::numeric_limits<arma::uword>::max()),
        static_cast<std::uintmax_t>(std::numeric_limits<std::size_t>::max() / sizeof(double))
    });
    if(rows > dimension_limit || cols > dimension_limit || (cols > 0 && rows > element_limit / cols)) {
        Rcpp::stop("%s exceeds the supported matrix size.", name);
    }
    return static_cast<arma::uword>(rows * cols);
}

class Family;
class Covariate;
class Orders;
class Neighborhood;
class CovariateList;

#include "family.h"
#include "neighbors.h"
#include "covariates.h"
#include "orders.h"
#include "design.h"
#include "parameter.h"
#include "model.h"
#include "fitting.h"

#endif
