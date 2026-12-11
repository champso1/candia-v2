// Math.cpp

#include "Candia-v2/Math.hpp"

namespace Candia2
{

	double factorial(uint x)
	{
		double res = 1.0;
		while (x > 1.0)
			res *= x--;
		return res;
	}

	uint64_t binom(uint64_t n, uint64_t k)
	{
		if (k > n)
			return 0;
		if (k == 0 || k == n)
			return 1;
    
		k = std::min(k, n - k); // Take advantage of symmetry
		uint64_t res = 1;
    
		for (uint64_t i=1; i<=k; ++i) {
			res = res*(n-i+1)/i;
		}
    
		return res;
	}
}
