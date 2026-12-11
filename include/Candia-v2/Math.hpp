/**
 *  @file Math.hpp
 *  @brief Contains miscellaneous mathematical routines
 */

#pragma once

#include "Candia-v2/Common.hpp"

namespace Candia2
{
	/**
	 *  @brief Performs \f$x!\f$
	 *  @param x the value to get the factorial of
	 */
	double factorial(uint x);

	/**
	 *  @brief Returns the binomial coefficient C(n,k)
	 *  @param n the 'n' in 'n choose k'
	 *  @param k the 'k' in 'n choose k'
	 */
	uint64_t binom(uint64_t n, uint64_t k);
};
