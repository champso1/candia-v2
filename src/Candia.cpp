// Candia.cpp

#include "Candia-v2/Candia.hpp"
#include "Candia-v2/Common.hpp"
#include "Candia-v2/Distribution.hpp"
#include "Candia-v2/Expression.hpp"
#include "Candia-v2/Grid.hpp"
#include "Candia-v2/SplittingFn.hpp"
#include "Candia-v2/SplittingFnQED.hpp"
#include "Candia-v2/OperatorMatrixElements.hpp"


// PDF indices
// 
// 0      gluon
// 1-6    quarks
// 7-12   antiquarks
// 13-18  q_i^-
// 19-24  q_i^+
// 25     q^(-)
// 26-30  q_{NS,1i}^(-)
// 31     q^(+)
// 32-36  q_{NS,1i}^(+)


namespace
{
	inline constexpr char const* CANDIA_OPENING_TEXT = 
		"============================================================\n"
    	"| \033[1mCandia-v2\033[0m — DGLAP evolution up to \033[1mN³LO\033[0m\n"
    	"| Based on Candia (C version)\n"
    	"| \033[2mPlease cite \033[4marXiv:2512.22667\033[0m\033[2m for this version and\033[0m\n"
		"| \033[2m\033[4marXiv:0803.0462\033[0m\033[2m for Candia-v1\033[0m\n"
    	"| \033[2m(Hampson, Guzzi)\033[0m\n"
		"============================================================\n";
		inline constexpr char const* CANDIA_CLOSING_TEXT = 
		"============================================================\n"
    	"| \033[1mCandia-v2\033[0m — DGLAP evolution up to \033[1mN³LO\033[0m\n"
    	"| Thanks for using this program!\n"
        "| \033[2mPlease cite \033[4marXiv:2512.22667\033[0m\033[2m for this version and\033[0m\n"
		"| \033[2m\033[4marXiv:0803.0462\033[0m\033[2m for Candia-v1\033[0m\n"
    	"| \033[2m(Hampson, Guzzi)\033[0m\n"
		"============================================================\n";

}

namespace Candia2
{
    DGLAPSolver::DGLAPSolver(
		uint order,
		Grid& grid,
		AlphaS const& alpha_s,
		double Qf, uint iterations, uint trunc_idx,
		Distribution const& initial_dist,
		double mur2_muf2) 
		: _order{order},  _grid{grid}, _Qf{Qf},
		  _alpha_s{alpha_s},
		  _mur2_muf2{mur2_muf2}, _log_mur2_muf2{std::log(mur2_muf2)}, _log_muf2_mur2{-std::log(mur2_muf2)},
		  _is_scale_difference{mur2_muf2 != 1.0},
		  _initial_dist{initial_dist},
		  _iterations{iterations}, _trunc_idx{trunc_idx},
		  _S({DISTS, trunc_idx+1, 2, grid.size()}),
		  _F(DISTS, ArrayGrid(grid.size()))
	{
		log(::CANDIA_OPENING_TEXT);

		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "Evolving with log(mu_R / mu_F) = log({:.1}) = {:.4}.", _mur2_muf2, _log_mur2_muf2);

		if (_order == 0 && _trunc_idx != 0) {
			log(LOG_WARNING, "DGLAP", "Specified value of the truncation index ({}) will be set to zero.", _trunc_idx);
			_trunc_idx = 0; // LO has exact singlet solution, do not add additional terms
		} else if (_trunc_idx < _order) {
			// the singlet recursion at order n writes to _S(n,...), so we need at least _order+1 slots
			log(LOG_WARNING, "DGLAP", "Specified value of the truncation index ({}) is below the perturbative order and will be set to {}.", _trunc_idx, _order);
			_trunc_idx = _order;
			_S.resize({_trunc_idx+1, 2, 2, grid.size()});
		}

		// the N3LO beta function, beta0 + beta1 a + beta2 a^2 + beta3 a^3 with a = alpha_s/(4 pi), factorizes in alpha_s as
		// (beta3/(4 pi)^3)*(alpha_s - r1)*(alpha_s^2 + b*alpha_s + c); the exact N3LO non-singlet solution is built on this,
		// so the roots must be those of the beta function used for alpha_s (hard-coded values were only accurate to ~1e-6)
		for (uint nf=1; nf<=6; ++nf) {
			const double p = 4.0*PI;
			const double b3 = _alpha_s.calcBeta3(nf)/(p*p*p);
			// as a monic cubic: alpha^3 + a2 alpha^2 + a1 alpha + a0
			const double a2 = _alpha_s.calcBeta2(nf)/(p*p)/b3;
			const double a1 = _alpha_s.calcBeta1(nf)/p/b3;
			const double a0 = _alpha_s.calcBeta0(nf)/b3;

			// its only real root (near -1), by Newton's method
			double r = -1.0;
			for (uint i=0; i<100; ++i) {
				const double step = (((r + a2)*r + a1)*r + a0)/((3.0*r + 2.0*a2)*r + a1);
				r -= step;
				if (std::abs(step) <= 1e-15*std::abs(r))
					break;
			}
			// dividing out (alpha - r1) leaves alpha^2 + b alpha + c
			_r1[nf] = r;
			_b[nf] = a2 + r;
			_c[nf] = a1 + r*_b[nf];
			ensure(_b[nf]*_b[nf] < 4.0*_c[nf], "the N3LO beta function for nf={} has more than one real root", nf);
		}

		auto to_string = [](std::array<double, 8> const& a) -> std::string {
			auto view =
				std::views::iota(1) | std::views::take(6)
				| std::views::transform([&a](int i){ return a[i]; });
			return vec_to_str(view);
		};
		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "r1 array: {}", to_string(_r1));
		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "b  array: {}", to_string(_b));
		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "c  array: {}", to_string(_c));

		ome::Candia2::loadOMEs();
		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "Loaded libome OMEs");
	}

	DGLAPSolver::DGLAPSolver(
		uint order,
		Grid& grid,
		AlphaS const& alpha_s, AlphaQED const& alpha_qed,
		double Qf, uint iterations, uint trunc_idx,
		Distribution const& initial_dist,
		double mur2_muf2) 
		: _order{order},  _grid{grid}, _Qf{Qf},
		  _alpha_s{alpha_s}, _alpha_qed{alpha_qed},
		  _mur2_muf2{mur2_muf2}, _log_mur2_muf2{std::log(mur2_muf2)}, _log_muf2_mur2{-std::log(mur2_muf2)},
		  _is_scale_difference{mur2_muf2 != 1.0},
		  _initial_dist{initial_dist},
		  _iterations{iterations}, _trunc_idx{trunc_idx}
	{
		log(::CANDIA_OPENING_TEXT);

		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "Evolving with log(mu_R / mu_F) = log({:.1}) = {:.4}.", _mur2_muf2, _log_mur2_muf2);

		if (_order == 0 && _trunc_idx != 0) {
			log(LOG_WARNING, "DGLAP", "Specified value of the truncation index ({}) will be set to zero.", _trunc_idx);
			_trunc_idx = 0; // LO has exact singlet solution, do not add additional terms
		} else if (_trunc_idx < _order) {
			// the singlet recursion at order n writes to _S(n,...), so we need at least _order+1 slots
			log(LOG_WARNING, "DGLAP", "Specified value of the truncation index ({}) is below the perturbative order and will be set to {}.", _trunc_idx, _order);
			_trunc_idx = _order;
			_S.resize({_trunc_idx+1, 2, 2, grid.size()});
		}

		// the N3LO beta function, beta0 + beta1 a + beta2 a^2 + beta3 a^3 with a = alpha_s/(4 pi), factorizes in alpha_s as
		// (beta3/(4 pi)^3)*(alpha_s - r1)*(alpha_s^2 + b*alpha_s + c); the exact N3LO non-singlet solution is built on this,
		// so the roots must be those of the beta function used for alpha_s (hard-coded values were only accurate to ~1e-6)
		for (uint nf=1; nf<=6; ++nf) {
			const double p = 4.0*PI;
			const double b3 = _alpha_s.calcBeta3(nf)/(p*p*p);
			// as a monic cubic: alpha^3 + a2 alpha^2 + a1 alpha + a0
			const double a2 = _alpha_s.calcBeta2(nf)/(p*p)/b3;
			const double a1 = _alpha_s.calcBeta1(nf)/p/b3;
			const double a0 = _alpha_s.calcBeta0(nf)/b3;

			// its only real root (near -1), by Newton's method
			double r = -1.0;
			for (uint i=0; i<100; ++i) {
				const double step = (((r + a2)*r + a1)*r + a0)/((3.0*r + 2.0*a2)*r + a1);
				r -= step;
				if (std::abs(step) <= 1e-15*std::abs(r))
					break;
			}
			// dividing out (alpha - r1) leaves alpha^2 + b alpha + c
			_r1[nf] = r;
			_b[nf] = a2 + r;
			_c[nf] = a1 + r*_b[nf];
			ensure(_b[nf]*_b[nf] < 4.0*_c[nf], "the N3LO beta function for nf={} has more than one real root", nf);
		}

		auto to_string = [](std::array<double, 8> const& a) -> std::string {
			auto view =
				std::views::iota(1) | std::views::take(6)
				| std::views::transform([&a](int i){ return a[i]; });
			return vec_to_str(view);
		};
		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "r1 array: {}", to_string(_r1));
		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "b  array: {}", to_string(_b));
		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "c  array: {}", to_string(_c));

		ome::Candia2::loadOMEs();
		log(LOG_DEBUG, "DGLAPSolver::DGLAPSolver()", "Loaded libome OMEs");

		_qed = true;
	}

	DGLAPSolver::~DGLAPSolver()
	{
		log(LOG_INFO, "DGLAP", "Exiting...");
		log(::CANDIA_CLOSING_TEXT);
	}

	void DGLAPSolver::loadAllExpressions()
    {
        createExpression<P0ns>(ExprName::P0ns);
        createExpression<P0qq>(ExprName::P0qq);
        createExpression<P0qg>(ExprName::P0qg);
        createExpression<P0gq>(ExprName::P0gq);
        createExpression<P0gg>(ExprName::P0gg);

		createExpression<P1nsm>(ExprName::P1nsm);
		createExpression<P1nsp>(ExprName::P1nsp);
		createExpression<P1qq>(ExprName::P1qq);
		createExpression<P1qg>(ExprName::P1qg);
		createExpression<P1gq>(ExprName::P1gq);
		createExpression<P1gg>(ExprName::P1gg);

		if (options.use_fortran_nnlo_splitfuncs) {
			log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "Loading Fortran versions of P2 splitting functions");
			createExpression<mvv_p2::P2nsm>(ExprName::P2nsm);
			createExpression<mvv_p2::P2nsp>(ExprName::P2nsp);
			createExpression<mvv_p2::P2nsv>(ExprName::P2nsv);
			createExpression<mvv_p2::P2qq>(ExprName::P2qq);
			createExpression<mvv_p2::P2qg>(ExprName::P2qg);
			createExpression<mvv_p2::P2gq>(ExprName::P2gq);
			createExpression<mvv_p2::P2gg>(ExprName::P2gg);
		} else {
			log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "Loading C++ versions of P2 splitting functions");
			createExpression<P2nsm>(ExprName::P2nsm);
			createExpression<P2nsp>(ExprName::P2nsp);
			createExpression<P2nsv>(ExprName::P2nsv);
			createExpression<P2qq>(ExprName::P2qq);
			createExpression<P2qg>(ExprName::P2qg);
			createExpression<P2gq>(ExprName::P2gq);
			createExpression<P2gg>(ExprName::P2gg);
		}
			
		createExpression<A2ns>(ExprName::A2ns);
		createExpression<A2gq>(ExprName::A2gq);
		createExpression<A2gg>(ExprName::A2gg);
		createExpression<A2hq>(ExprName::A2hq);
		createExpression<A2hg>(ExprName::A2hg);
		auto it = std::ranges::find(_p3_approx_types, P3ApproxType::Exact);
		bool using_exact_p3ns = it != _p3_approx_types.end();
		
		if (options.use_fortran_n3lo_splitfuncs && using_exact_p3ns)
			log(LOG_ERROR, "DGLAPSolver::loadAllExpressions()", "Cannot use both the Fortran P3s and the exact (the Fortran versions are approximate)");
		
		if (options.use_fortran_n3lo_splitfuncs) {
			log(LOG_DEBUG, "DGLAPSolver::loadAllExpression()", "Loading Fortran versions of P3 splitting functions");
			createExpression<mvv_p3::P3nsm>(ExprName::P3nsm, _p3_approx_types[static_cast<uint>(ExprName::P3nsm)]);
			createExpression<mvv_p3::P3nsp>(ExprName::P3nsp, _p3_approx_types[static_cast<uint>(ExprName::P3nsp)]);
			createExpression<mvv_p3::P3nsv>(ExprName::P3nsv, _p3_approx_types[static_cast<uint>(ExprName::P3nsv)]);
			createExpression<mvv_p3::P3qq>(ExprName::P3qq, _p3_approx_types[static_cast<uint>(ExprName::P3qq)]);
			createExpression<mvv_p3::P3qg>(ExprName::P3qg, _p3_approx_types[static_cast<uint>(ExprName::P3qg)]);
			createExpression<mvv_p3::P3gq>(ExprName::P3gq, _p3_approx_types[static_cast<uint>(ExprName::P3gq)]);
			createExpression<mvv_p3::P3gg>(ExprName::P3gg, _p3_approx_types[static_cast<uint>(ExprName::P3gg)]);
		} else {
			log(LOG_DEBUG, "DGLAPSolver::loadAllExpression()", "Loading C++ versions of P3 splitting functions");
		    // the singlet P_qq = P_ns^+ + P_ps takes approximations from both nsp and ps
			// since the nsp can be approx or exact, we construct them separately
			if (_p3_approx_types[static_cast<uint>(ExprName::P3qq)] != P3ApproxType::Exact) {
				const P3ApproxType nsp_type = _p3_approx_types[static_cast<uint>(ExprName::P3nsp)];
				std::unique_ptr<SplittingFunction> ns_plus{};
				if (nsp_type == P3ApproxType::Exact)
					ns_plus = std::make_unique<p3_exact::P3nsp>();
				else
					ns_plus = std::make_unique<P3nsp>(nsp_type);
				createExpression<P3qqFromParts>(
					ExprName::P3qq,
					std::move(ns_plus),
					std::make_unique<P3ps>(_p3_approx_types[static_cast<uint>(ExprName::P3qq)]));
			} else {
				const P3ApproxType nsp_type = _p3_approx_types[static_cast<uint>(ExprName::P3nsp)];
				
				std::unique_ptr<SplittingFunction> ns_plus{};
				std::unique_ptr<SplittingFunction> ps = std::make_unique<p3_exact::P3ps>();
				if (nsp_type == P3ApproxType::Exact)
					ns_plus = std::make_unique<p3_exact::P3nsp>();
				else
					ns_plus = std::make_unique<P3nsp>(nsp_type);
				createExpression<P3qqFromParts>(
					ExprName::P3qq,
					std::move(ns_plus),
					std::move(ps));
			}
			createExpression<P3qg>(ExprName::P3qg, _p3_approx_types[static_cast<uint>(ExprName::P3qg)]);
			createExpression<P3gq>(ExprName::P3gq, _p3_approx_types[static_cast<uint>(ExprName::P3gq)]);
			createExpression<P3gg>(ExprName::P3gg, _p3_approx_types[static_cast<uint>(ExprName::P3gg)]);

			if (_p3_approx_types[static_cast<uint>(ExprName::P3nsm)] == P3ApproxType::Exact) {
				log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "using exact P3nsm");
				createExpression<p3_exact::P3nsm>(ExprName::P3nsm);
			} else {
				log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "using approx P3nsm");
				createExpression<P3nsm>(ExprName::P3nsm, _p3_approx_types[static_cast<uint>(ExprName::P3nsm)]);
			}
			if (_p3_approx_types[static_cast<uint>(ExprName::P3nsp)] == P3ApproxType::Exact) {
				log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "using exact P3nsp");
				createExpression<p3_exact::P3nsp>(ExprName::P3nsp);
			} else {
				log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "using approx P3nsp");
				createExpression<P3nsp>(ExprName::P3nsp, _p3_approx_types[static_cast<uint>(ExprName::P3nsp)]);
			}
			if (_p3_approx_types[static_cast<uint>(ExprName::P3nsv)] == P3ApproxType::Exact) {
				log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "using exact P3nsv");
				createExpression<p3_exact::P3nsv>(ExprName::P3nsv);
			} else {
				log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "using approx P3nsv");
				createExpression<P3nsv>(ExprName::P3nsv, _p3_approx_types[static_cast<uint>(ExprName::P3nsv)]);
			}
		}

		// the C-even (q + qbar) non-singlet OME is libome's "Even", the C-odd (q - qbar) one its "Odd"
		createExpression<OpMatElemN3LO>(ExprName::A3nsm, ome::Candia2::AqqQNSOdd);
		createExpression<OpMatElemN3LO>(ExprName::A3nsp, ome::Candia2::AqqQNSEven);
		createExpression<OpMatElemN3LO>(ExprName::A3gq, ome::Candia2::AgqQ);
		createExpression<OpMatElemN3LO>(ExprName::A3gg, ome::Candia2::AggQ);
		createExpression<OpMatElemN3LO>(ExprName::A3hq, ome::Candia2::AQqPS);
		createExpression<OpMatElemN3LO>(ExprName::A3hg, ome::Candia2::AQg);
		createExpression<OpMatElemN3LO>(ExprName::A3psqq, ome::Candia2::AqqQPS);
		createExpression<OpMatElemN3LO>(ExprName::A3sqg, ome::Candia2::AqgQ);
		createExpression<OpMatElemN3LO>(ExprName::A3PSshq, ome::Candia2::AQqPSs);
		log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "Successfully loaded all P3 OMEs from libome:");

		log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "Using the following P3 approximation types:");
		for (uint i=static_cast<uint>(ExprName::P3nsm); i<=static_cast<uint>(ExprName::P3gg); ++i) {
			auto exprname = static_cast<ExprName>(i);
			auto approxtype = _p3_approx_types[i];

			std::string exprname_str{}, approxtype_str{};
			switch (exprname) {
				case ExprName::P3nsm: exprname_str = "P3nsm"; break;
				case ExprName::P3nsp: exprname_str = "P3nsp"; break;
				case ExprName::P3nsv: exprname_str = "P3nsv"; break;
				case ExprName::P3qq: exprname_str = "P3qq"; break;
				case ExprName::P3qg: exprname_str = "P3qg"; break;
				case ExprName::P3gq: exprname_str = "P3gq"; break;
				case ExprName::P3gg: exprname_str = "P3gg"; break;
				default: throw std::runtime_error("unreachable");
			}
			switch (approxtype) {
				case P3ApproxType::Imod1: approxtype_str = "Imod1"; break;
				case P3ApproxType::Imod2: approxtype_str = "Imod2"; break;
				case P3ApproxType::ImodAvg: approxtype_str = "ImodAvg"; break;
				case P3ApproxType::Exact: approxtype_str = "Exact"; break;
			}
			log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "  - {} => {}", exprname_str, approxtype_str);
		}

		log(LOG_DEBUG, "DGLAPSolver::loadAllExpressions()", "trying to load QED expressions");
		createExpression<P0ff>(ExprName::P0ff);
		createExpression<P0uu>(ExprName::P0uu);
		createExpression<P0dd>(ExprName::P0dd);
		createExpression<P0ll>(ExprName::P0ll);

		createExpression<P0fy>(ExprName::P0fy);
		createExpression<P0uy>(ExprName::P0uy);
		createExpression<P0dy>(ExprName::P0dy);
		createExpression<P0ly>(ExprName::P0ly);

		createExpression<P0yf>(ExprName::P0yf);
		createExpression<P0yu>(ExprName::P0yu);
		createExpression<P0yd>(ExprName::P0yd);
		createExpression<P0yl>(ExprName::P0yl);
			
		createExpression<P0yy>(ExprName::P0yy);
    }

	void DGLAPSolver::buildKernels()
	{
		// the splitting functions of each order start at these names
		constexpr std::array<ExprName, 4> order_starts{ExprName::P0ns, ExprName::P1nsm, ExprName::P2nsm, ExprName::P3nsm};
		const uint end = (_order+1 < order_starts.size()) ?
			static_cast<uint>(order_starts[_order+1]) :
			_num_splitting_functions;

		for (uint i=0; i<_num_splitting_functions; i++) {
			if (i < end)
				buildKernel(static_cast<ExprName>(i));
			else
				_kernels[i] = ConvolutionKernel{};
		}

		if (_qed) {
			auto starts = static_cast<uint>(ExprName::P0ff);
			for (uint i=starts; i<static_cast<uint>(ExprName::Count); ++i)
				buildKernel(static_cast<ExprName>(i));
		}
	}

    void DGLAPSolver::setupCoefficients()
    {
	    for (uint k=0; k<_grid.size(); k++) {
			for (uint j=13; j<=18; j++)
				getNonSingletCoeffValue(j, k) = getNonSingletCoeffValue(j-12, k)-getNonSingletCoeffValue(j-6, k);
		
			getNonSingletCoeffValue(25, k)=0.;
			for (uint j=13; j<=18; j++)
				getNonSingletCoeffValue(25, k) += getNonSingletCoeffValue(j, k);

			for (uint j=26; j<=30; j++)
				getNonSingletCoeffValue(j, k) = getNonSingletCoeffValue(13, k)-getNonSingletCoeffValue(j-12, k);

			for (uint j=19; j<=24; j++)
				getNonSingletCoeffValue(j, k) = getNonSingletCoeffValue(j-18, k)+getNonSingletCoeffValue(j-12, k);

			_S(0,1,0,k) = 0.0;
			for (uint j=19; j<=24; j++)
				_S(0,1,0,k) += getNonSingletCoeffValue(j, k);
		
			for (uint j=32; j<=36; j++)
				getNonSingletCoeffValue(j, k)=getNonSingletCoeffValue(19, k)-getNonSingletCoeffValue(j-12, k);
		}
    }

	void DGLAPSolver::setupQEDCoefficients()
    {
	    log(LOG_WARNING, "DGLAPSolver::setupQEDCoefficients()", "not implemented (nor needed, atm?)");
    }

	void DGLAPSolver::fixDistributions(
		std::vector<ArrayGrid>& resum_ns,
		std::vector<ArrayGrid>& resum_singlet,
		std::vector<ArrayGrid>& resum)
    {
        for (uint t=1; t<=_trunc_idx; ++t) {
			for (uint j=0; j<=1; ++j) {
				for (uint n=0; n<=1; ++n) 
					std::ranges::fill(_S(t,j,n), 0.0);
			}
        }

		if (_evol_type == EvolType::Truncated) {
			for (uint t=1; t<=_trunc_idx; ++t) {
				for (uint j=0; j<_F.size(); ++j) {
					for (uint n=0; n<=1; ++n) 
						std::ranges::fill(_S_NS(t,j,n), 0.0);
				}
			}
		}

		for (uint j=0; j<=1; ++j)
			std::ranges::copy(resum_singlet[j*31], resum[j*31].begin());
		switch (_order) {
			case 0:
			case 1: {
				for (uint j=13; j<=12+_nf; j++)
					std::ranges::copy(resum_ns[j], resum[j].begin());
				for (uint j=32; j<=30+_nf; j++)
					std::ranges::copy(resum_ns[j], resum[j].begin());
			} break;
			case 2:
			case 3: {
				for (uint j=26; j<=24+_nf; ++j)
					std::ranges::copy(resum_ns[j], resum[j].begin());
				for (uint j=32; j<=30+_nf; ++j)
					std::ranges::copy(resum_ns[j], resum[j].begin());
				std::ranges::copy(resum_ns[25], resum[25].begin());
			} break;
		}

        double Nf = static_cast<double>(_nf);
		for (uint k=0; k<_grid.size();k++) {
			if (_order>=2) {
				resum[13](k) = resum[25](k);
				for (uint j=26; j<=24+_nf; j++)
					resum[13](k) += resum[j](k);
				resum[13](k) /= Nf;
				for (uint j=14; j<=12+_nf; j++)
					resum[j](k) = resum[13](k) - resum[j+12](k);
			}

			resum[19](k) = resum[31](k);
			for (uint j=32; j<=30+_nf; j++)
				resum[19](k) += resum[j](k);
			resum[19](k) /= Nf;

			for (uint j=20; j<=18+_nf; j++)
				resum[j](k) = resum[19](k) - resum[j+12](k);

			for (uint j=1; j<=_nf; j++) {
				resum[j](k)   =0.5*(resum[j+18](k) + resum[j+12](k));
				resum[j+6](k) =0.5*(resum[j+18](k) - resum[j+12](k));
			}

			if (_order<2) {
				resum[25](k)=0.0;
				for (uint j=13; j<=12+_nf; j++)
					resum[25](k) += resum[j](k);

				for (uint j=26; j<=24+_nf; j++)
					resum[j](k) = resum[13](k) - resum[j-12](k);
			}
		}
    }

	void DGLAPSolver::fixQEDDistributions(
		std::vector<ArrayGrid>& resum_ns,
		std::vector<ArrayGrid>& resum_singlet,
		std::vector<ArrayGrid>& resum)
    {
	    auto deltaud = static_cast<uint>(QEDPartonIndices::DELTAUD);
		auto sigma = static_cast<uint>(QEDPartonIndices::SIGMA);
		auto gluon = static_cast<uint>(QEDPartonIndices::G);
		auto photon = static_cast<uint>(QEDPartonIndices::PHOTON);
		auto sigmal = static_cast<uint>(QEDPartonIndices::SIGMAL);
		std::array s_dists{deltaud, sigma, gluon, photon, sigmal};

		auto uv = static_cast<uint>(QEDPartonIndices::UV);
		auto dv = static_cast<uint>(QEDPartonIndices::DV);
		auto deltauc = static_cast<uint>(QEDPartonIndices::DELTAUC);
		auto deltads = static_cast<uint>(QEDPartonIndices::DELTADS);
		auto deltasb = static_cast<uint>(QEDPartonIndices::DELTASB);
		auto deltal2 = static_cast<uint>(QEDPartonIndices::DELTAL2);
		auto deltal3 = static_cast<uint>(QEDPartonIndices::DELTAL3);
		std::array ns_dists{uv, dv, deltauc, deltads, deltasb, deltal2, deltal3};
		
		for (uint j : s_dists)
			std::ranges::copy(resum_singlet[j], resum[j].begin());
		for (uint j : ns_dists)
			std::ranges::copy(resum_ns[j], resum[j].begin());

		auto ep = static_cast<uint>(QEDPartonIndices::EP);
		auto mup = static_cast<uint>(QEDPartonIndices::MUP);
		auto taup = static_cast<uint>(QEDPartonIndices::TAUP);
		for (uint k=0; k<_grid.size(); ++k) {
			resum[ep][k] = (2.0*resum[sigmal][k] + resum[deltal3][k] + 3.0*resum[deltal2][k])/6.0;
			resum[mup][k] = (2.0*resum[sigmal][k] + resum[deltal3][k] - 3.0*resum[deltal2][k])/6.0;
			resum[taup][k] = (resum[sigmal][k] - resum[deltal3][k])/3.0;
		}
    }

	void DGLAPSolver::fixDistributionsForce(std::vector<ArrayGrid>& resum)
	{
		for (uint j=0; j<=1; ++j)
			std::ranges::copy(getSingletCoeffArray(j), resum[j*31].begin());
		switch (_order) {
			case 0:
			case 1: {
				for (uint j=13; j<=12+_nf; j++)
					std::ranges::copy(getNonSingletCoeffArray(j), resum[j].begin());
				for (uint j=32; j<=30+_nf; j++)
					std::ranges::copy(getNonSingletCoeffArray(j), resum[j].begin());
			} break;
			case 2:
			case 3: {
				for (uint j=26; j<=24+_nf; ++j)
					std::ranges::copy(getNonSingletCoeffArray(j), resum[j].begin());
				for (uint j=32; j<=30+_nf; ++j)
					std::ranges::copy(getNonSingletCoeffArray(j), resum[j].begin());
				std::ranges::copy(getNonSingletCoeffArray(25), resum[25].begin());
			} break;
		}

        double Nf = static_cast<double>(_nf);
		for (uint k=0; k<_grid.size();k++) {
			if (_order>=2) {
				resum[13](k)=resum[25](k);
				for (uint j=26; j<=24+_nf; j++)
					resum[13](k) += resum[j](k);
				resum[13](k) /= Nf;
				for (uint j=14; j<=12+_nf; j++)
					resum[j](k) = resum[13](k) - resum[j+12](k);
			}

			resum[19](k) = resum[31](k);
			for (uint j=32; j<=30+_nf; j++)
				resum[19](k) += resum[j](k);
			resum[19](k) /= Nf;

			for (uint j=20; j<=18+_nf; j++)
				resum[j](k) = resum[19](k) - resum[j+12](k);

			for (uint j=1; j<=_nf; j++) {
				resum[j](k)   = 0.5*(resum[j+18](k) + resum[j+12](k));
				resum[j+6](k) = 0.5*(resum[j+18](k) - resum[j+12](k));
			}

			if (_order<2) {
				resum[25](k)=0.0;
				for (uint j=13; j<=12+_nf; j++)
					resum[25](k) += resum[j](k);

				for (uint j=26; j<=24+_nf; j++)
					resum[j](k) = resum[13](k) - resum[j-12](k);
			}
		}
	}

	void DGLAPSolver::setupTruncatedDistributions()
	{
		log(LOG_DEBUG, "Grid", "Using truncated ansatz for non-singlet sector.");

		_S_NS.resize({_trunc_idx+1, DISTS, 2, _grid.size()});

		for (uint j=0; j<DISTS; ++j) {
			switch (_order) {
				case 0: std::ranges::copy(_A(j,0), _S_NS(0,j,0).begin()); break;
				case 1: std::ranges::copy(_B(j,0,0), _S_NS(0,j,0).begin()); break;
				case 2: std::ranges::copy(_C(j,0,0,0), _S_NS(0,j,0).begin()); break;
				case 3: std::ranges::copy(_D(j,0,0,0,0), _S_NS(0,j,0).begin()); break;
			}
		}
		
		_A.clear();
		_B.clear();
		_C.clear();
		_D.clear();
	}

	
	std::vector<ArrayGrid> const& DGLAPSolver::evolveQED()
	{
		if (_qed && !_alpha_qed.has_value())
			log(LOG_ERROR, "DGLAPSolver::evolveQED()", "wanting to do QED without having initialized alpha_qed somehow");
		
		auto& alphaqed = _alpha_qed.value();

		auto num_dists = static_cast<uint>(QEDPartonIndices::COUNT);
		_A_QED.resize({num_dists, 2, _iterations, _grid.size()});
		_S_QED.resize({num_dists, 2, _iterations, _grid.size()});
		_S_QED2.resize({num_dists, _iterations, _grid.size()});
		_A_QED.zero();
		_S_QED.zero();

		auto s_accessor = [&](uint j, uint k) -> double& { return _S_QED(j,0,0,k); };
		auto ns_accessor = [&](uint j, uint k) -> double& { return _A_QED(j,0,0,k); };
		_initial_dist.fillCoeffs(s_accessor, ns_accessor, _grid.points());

		log(LOG_INFO, "DGLAP", "Evolving to {} flavors.", _alpha_s.nff());
		loadAllExpressions();
		
		std::vector<ArrayGrid> final_dists(num_dists, ArrayGrid(_grid.size()));

		// since we now only store two iterations at once,
		// we create these temporary arrays that will store the results of the resummation
		// since they were originally stored in the s=0 part that no longer exists
		// they are then copied to the _F final dists or the s=0 of the next iteration
		std::vector<ArrayGrid> resum_ns(num_dists, ArrayGrid(_grid.size()));
		std::vector<ArrayGrid> resum_singlet(num_dists, ArrayGrid(_grid.size()));
		std::vector<ArrayGrid> resum(num_dists, ArrayGrid(_grid.size()));
		
		for (_nf=_alpha_s.nfi(); _nf<=_alpha_s.nff(); _nf++) {
			log(LOG_DEBUG, "DGLAP", "Setting nf={}", _nf);
			bool last_loop = _nf == _alpha_s.nff();

			log(LOG_DEBUG, "DGLAP", "Setting up distributions for evolution.");
			setupQEDCoefficients();
			log(LOG_DEBUG, "DGLAP", "Finished setting up distributions for evolution.");

			// if the next mass is zero, we are already done
			// but this shouldn't really be hit
			// TODO: handle lepton masses?
			if (_alpha_s.masses(_nf+1) == 0.0) {
				log(LOG_WARNING, "DGLAP", "Next mass is zero. Quitting...");
				break;
			}

		    // update all values
			_alpha_s.update(_nf);
			alphaqed.update(_nf, _nl);
			log(LOG_DEBUG, "DGLAP", "Loading relevant splitting function / OME values into cache");
			for (auto& expr : _expressions) {
				if (!expr)
					continue;
				if (auto* qedsf = dynamic_cast<SplitFuncQED*>(expr.get()))
					qedsf->update(_nf, alphaqed.beta0(), _log_muf2_mur2, _nl);
				else if (auto* sf = dynamic_cast<SplittingFunction*>(expr.get()))
					sf->update(_nf, _alpha_s.beta0(), _log_muf2_mur2);
				else if (auto* ome = dynamic_cast<OpMatElem*>(expr.get()))
					ome->update(_log_muf2_mur2, _nf); 
					
				expr->preCalc();
			}
			
			log(LOG_DEBUG, "DGLAP", "Retrieving values of alpha_s, and calculating all logarithm factors");
			bool resum_tab = _alpha_s.resumTabulated();
			bool resum_threshold = !resum_tab;
			_alpha0 = _alpha_s.post(_nf);
			_alpha1 = resum_tab ? 
				_alpha_s.evaluate(_alpha_s.masses(_nf), _Qf, _alpha0) :
				_alpha_s.pre(_nf+1);
			auto alphaqedvals = alphaqed.initFinalAlpha();
			_alphaqed0 = alphaqedvals.first;
			_alphaqed1 = alphaqedvals.second;
			
			double beta0qcd = _alpha_s.beta0();
			double beta0qed = alphaqed.beta0();
			double L0QCD = std::log(_alpha1/_alpha0);
			double L0QED = std::log(_alphaqed1/_alphaqed0);

			log(LOG_DEBUG, "DGLAP::evolve()", "Values of coupling factors and whatnot:");
			log(LOG_DEBUG, "DGLAP::evolve()", "  - L1QCD    = {: }", L0QCD);
			log(LOG_DEBUG, "DGLAP::evolve()", "  - L1QED    = {: }", L0QED);
			log(LOG_DEBUG, "DGLAP::evolve()", "  - beta0QCD = {: }", beta0qcd);
			log(LOG_DEBUG, "DGLAP::evolve()", "  - beta0QED = {: }", beta0qed);
			
			log(LOG_DEBUG, "DGLAP", "Doing {} resummation", (resum_tab ? "tabulated" : "threshold" ));
			log(LOG_DEBUG, "DGLAP", "AlphaS: {} --> {}", _alpha0, _alpha1);
			log(LOG_DEBUG, "DGLAP", "AlphaQED: {} --> {}", _alphaqed0, _alphaqed1);
			
			
			// only do evolution if alphas are different
			// (i.e. energy scales are different)
			if (_alpha0 != _alpha1) {
				log(LOG_DEBUG, "DGLAP", "Precomputing the convolutions with the splitting functions...");
				buildKernels();
				log(LOG_DEBUG, "DGLAP", "Starting QED evolution and resummation...");
				evolveQED(resum_singlet, resum_ns, L0QED, L0QCD);
				log(LOG_DEBUG, "DGLAP", "Finished QED evolution and resummation.");
				log(LOG_DEBUG, "DGLAP", "Fixing distributions...");
				fixQEDDistributions(resum_ns, resum_singlet, resum);
				// if we just resummed to a tabulated value,
				// _F contains our final distributions
				// we can just copy
				if (resum_tab) {
					log(LOG_DEBUG, "DGLAP", "Moving distributions into output array.");
					_F = std::move(resum);
				} else if (resum_threshold) {
					log(LOG_ERROR, "DGLAP", "Cannot do this yet.");
				}
			} else { // if (alpha0 != alpha1)
				// if we've done no evolutions or anything,
				// we want to make sure we return correctly
				// the initial distributions
				if (last_loop) {
					fixDistributionsForce(resum);
					_F = std::move(resum);
					break;
				}
			}
		} // for (_nf=_nfi; ; _nf++)

		log(LOG_INFO, "DGLAP", "Done!");
		return _F;
	} // evolveQED()

	std::vector<ArrayGrid> const& DGLAPSolver::_evolve_function(EvolType evol_type)
	{
		_evol_type = evol_type;
	    
		auto num_dists = static_cast<uint>(StandardPartonIndices::COUNT);
		auto s_accessor =
			[&](uint j, uint k) -> double& {
				return _S(0,j,0,k);
			};
		if (_evol_type == EvolType::Truncated) {
			_S_NS.resize({_trunc_idx+1, num_dists, 2, _grid.size()});
			auto ns_accessor =
				[&](uint j, uint k) -> double& {
					return _S_NS(0,j,0,k);
				};
			_initial_dist.fillCoeffs(s_accessor, ns_accessor, _grid.points());
		} else {
			switch (_order) {
				case 0: _A.resize({num_dists, 2, _grid.size()}); break;
				case 1: _B.resize({num_dists, 2, _iterations, _grid.size()}); break;
				case 2: _C.resize({num_dists, 2, _iterations, _iterations, _grid.size()}); break;
				case 3: _D.resize({num_dists, 2, _iterations, _iterations, _iterations, _grid.size()}); break;
				default: throw std::runtime_error("unreachable");
			}
			auto ns_accessor =
				[&](uint j, uint k) -> double& {
					switch (_order) {
						case 0: return _A(j,0,k); break;
						case 1: return _B(j,0,0,k); break;
						case 2: return _C(j,0,0,0,k); break;
						case 3: return _D(j,0,0,0,0,k); break;
						default: throw std::runtime_error("unreachable");
					}
				};
			_initial_dist.fillCoeffs(s_accessor, ns_accessor, _grid.points());
		}
	    
		
	    log(LOG_INFO, "DGLAP", "Evolving to {} flavors.", _alpha_s.nff());
		loadAllExpressions();
		
		std::vector<ArrayGrid> final_dists(num_dists, ArrayGrid(_grid.size()));

		// since we now only store two iterations at once,
		// we create these temporary arrays that will store the results of the resummation
		// since they were originally stored in the s=0 part that no longer exists
		// they are then copied to the _F final dists or the s=0 of the next iteration
		std::vector<ArrayGrid> resum_ns(num_dists, ArrayGrid(_grid.size()));
		std::vector<ArrayGrid> resum_singlet(num_dists, ArrayGrid(_grid.size()));
		std::vector<ArrayGrid> resum(num_dists, ArrayGrid(_grid.size()));
		
		for (_nf=_alpha_s.nfi(); _nf<=_alpha_s.nff(); _nf++) {
			log(LOG_DEBUG, "DGLAP", "Setting nf={}", _nf);
			bool last_loop = _nf == _alpha_s.nff();

			log(LOG_DEBUG, "DGLAP", "Setting up distributions for evolution.");
			setupCoefficients();
			log(LOG_DEBUG, "DGLAP", "Finished setting up distributions for evolution.");

			// if the next mass is zero, we are already done
			// but this shouldn't really be hit
			// TODO: handle lepton masses?
			if (_alpha_s.masses(_nf+1) == 0.0) {
				log(LOG_WARNING, "DGLAP", "Next mass is zero. Quitting...");
				break;
			}

			// update all values
			_alpha_s.update(_nf);
			log(LOG_DEBUG, "DGLAP", "Loading relevant splitting function / OME values into cache");
			for (auto& expr : _expressions) {
				if (auto* sf = dynamic_cast<SplittingFunction*>(expr.get()))
					sf->update(_nf, _alpha_s.beta0(), _log_muf2_mur2);
				else if (auto* ome = dynamic_cast<OpMatElem*>(expr.get()))
					ome->update(_log_muf2_mur2, _nf);
				expr->preCalc();
			}
			
			log(LOG_DEBUG, "DGLAP", "Retrieving values of alpha_s, and calculating all logarithm factors");
			bool resum_tab = _alpha_s.resumTabulated();
			bool resum_threshold = !resum_tab;
			_alpha0 = _alpha_s.post(_nf);
			_alpha1 = resum_tab ? 
				_alpha_s.evaluate(_alpha_s.masses(_nf), _Qf, _alpha0) :
				_alpha_s.pre(_nf+1);
			
			double beta0 = _alpha_s.beta0();
			double beta1 = _alpha_s.beta1();
			double beta2 = _alpha_s.beta2();
			double r1 = _r1[_nf];
			double b = _b[_nf];
			double c = _c[_nf];
			double L1 = std::log(_alpha1/_alpha0);
			double L2{}, L3{}, L4{};
			if (_order == 1) {
				L2 = std::log((_alpha1*beta1 + 4.0*PI*beta0)
								/(_alpha0*beta1 + 4.0*PI*beta0));
			} else if (_order == 2) {
				L2 = std::log((16.0*PI_2*beta0 + 4.0*PI*_alpha1*beta1 + _alpha1*_alpha1*beta2)
							 /(16.0*PI_2*beta0 + 4.0*PI*_alpha0*beta1 + _alpha0*_alpha0*beta2));
				
				// analytic continuation for arctan
				double aux=4.0*beta0*beta2 - beta1*beta1;
				if (aux > 0) {
					L3 = std::atan(2.0*PI*(_alpha1-_alpha0)*std::sqrt(aux)
						          /(2.*PI*(8.*PI*beta0+(_alpha1+_alpha0)*beta1)+_alpha1*_alpha0*beta2)
					)/std::sqrt(aux);
				} else {
					log(LOG_WARNING, "DGLAP", "Encountered argument of square root that is <0. Doing analytic continuation.");
					L3 = std::atanh(2.*PI*(_alpha1-_alpha0)*std::sqrt(-aux)
						           /(2.*PI*(8.*PI*beta0+(_alpha1+_alpha0)*beta1)+_alpha1*_alpha0*beta2)
					)/std::sqrt(-aux);
				}
			} else if (_order == 3) {
				// NOTE: equation 2 and recursion relation 2 are determined from the log with the quadratic terms,
				// which were initially called L3, so I swapped them
				L3 = std::log((_alpha1 - r1)/(_alpha0 - r1));
				L2 = std::log((_alpha1*_alpha1 + b*_alpha1 + c)/(_alpha0*_alpha0 + b*_alpha0 + c));
				double aux = std::sqrt(-b*b + 4*c); // never negative, no need for analytic continuation
				L4 = std::atan((_alpha1-_alpha0)*aux / (2.0*_alpha0*_alpha1 + (_alpha0+_alpha1)*b + 2.0*c))/aux;
			}

			log(LOG_DEBUG, "DGLAP::evolve()", "Values of QCD log coeffs:");
			std::vector<std::pair<double, std::string_view>> coeffs{{L1, "L1"}, {L2, "L2"}, {L3, "L3"}, {L4, "L4"}};
			for (auto [x, xname] : coeffs)
				log(LOG_DEBUG, "DGLAP::evolve()", "  - {} = {: }", xname, x);
			
			log(LOG_DEBUG, "DGLAP", "Doing {} resummation", (resum_tab ? "tabulated" : "threshold" ));
			log(LOG_DEBUG, "DGLAP", "AlphaS: {} --> {}", _alpha0, _alpha1);

			// only do evolution if alphas are different
			// (i.e. energy scales are different)
			if (_alpha0 != _alpha1) {
				log(LOG_DEBUG, "DGLAP", "Precomputing the convolutions with the splitting functions...");
				buildKernels();
				log(LOG_DEBUG, "DGLAP", "Starting singlet evolution and resummation...");
				evolveSinglet(resum_singlet, L1);
				log(LOG_DEBUG, "DGLAP", "Finished singlet evolution and resummation.");
				log(LOG_DEBUG, "DGLAP", "Starting non-singlet evolution and resummation...");
				_evol_type == EvolType::Exact ?
					evolveNonSinglet(resum_ns, L1, L2, L3, L4) :
					evolveNonSingletTrunc(resum_ns, L1);
				log(LOG_DEBUG, "DGLAP", "Finished non-singlet evolution and resummation.");

				log(LOG_DEBUG, "DGLAP", "Fixing distributions...");
				fixDistributions(resum_ns, resum_singlet, resum);
				log(LOG_DEBUG, "DGLAP", "Finished fixing distributions.");

				// if we just resummed to a tabulated value,
				// _F contains our final distributions
				// we can just copy
				if (resum_tab) {
					log(LOG_DEBUG, "DGLAP", "Moving distributions into output array.");
					_F = std::move(resum);
				} else if (resum_threshold) {
					log(LOG_DEBUG, "DGLAP", "Moving distributions into the initial conditions of the next iteration.");
					// if we just resummed to a threshold energy,
					// then we need to recopy the resultant distributions
					// from the temporary array
					// back to the n=0 piece
					for (uint j=0; j<DISTS; ++j) {
						std::ranges::copy(resum[j], getNonSingletCoeffArray(j).begin());
					}
					for (uint j=0; j<=1; ++j)
						std::ranges::copy(resum[j*31], _S(0,j,0).begin());
				}
			} else { // if (alpha0 != alpha1)
				// nothing to evolve in the last interval (e.g. Qf is the initial energy,
				// or sits exactly on a threshold that we have just matched across),
				// so the result is whatever is in the coefficients now:
				// the initial distributions, or the matched ones
				if (last_loop) {
					fixDistributionsForce(resum);
					_F = std::move(resum);
					break;
				}
			}

			// +1 is the mass at the end of the current threshold,
			// so if +2 is zero then there is no next threshold,
			// meaning there is no use to do heavy flavor treatment/matching
			if (resum_threshold && _order>=2 && _alpha_s.masses(_nf+2)!=0.0)
				heavyFlavorTreatment();
			
		} // for (_nf=_nfi; ; _nf++)

		log(LOG_INFO, "DGLAP", "Done!");
		return _F;
	} // _evolve_function()


	std::vector<ArrayGrid> DGLAPSolver::calculateSubtractionPDFs()
	{
		double as = _alpha1/(4.0*PI);
		double as2 = as*as;
		double as3 = as2*as;
		double mc = _initial_dist.masses(DIST_C);
		double mc2 = mc*mc;
		double mb = _initial_dist.masses(DIST_B);
		double mb2 = mb*mb;
		double qf2 = _Qf*_Qf;
		

		auto zero_func = [](double,double){ return 0.0; };
	    auto a1qg_reg_func = [](double lm, double nf, double x) {
			auto ome_reg = ome::AQg_reg[1];
			return ome_reg(lm, nf, x); };
		OpMatElemCustom _a1hg(a1qg_reg_func, zero_func, zero_func);

		auto a2hq_reg_func = [](double lm, double nf, double x) {
			auto ome_reg = ome::AQqPS_reg[2];
			return ome_reg(lm, nf, x); };
		OpMatElemCustom _a2hq(a2hq_reg_func, zero_func, zero_func);
		
		auto a2hg_reg_func = [](double lm, double nf, double x) {
			auto ome_reg = ome::AQg_reg[2];
			return ome_reg(lm, nf, x); };
		OpMatElemCustom _a2hg(a2hg_reg_func, zero_func, zero_func);

		auto a3hq_reg_func = [](double lm, double nf, double x) {
			auto ome_reg = ome::AQqPS_reg[3];
			return ome_reg(lm, nf, x); };
		OpMatElemCustom _a3hq(a3hq_reg_func, zero_func, zero_func);
		
		auto a3hg_reg_func = [](double lm, double nf, double x) {
			auto ome_reg = ome::AQg_reg[3];
			return ome_reg(lm, nf, x); };
		OpMatElemCustom _a3hg(a3hg_reg_func, zero_func, zero_func);


		// libome takes the number of light flavours, i.e. those below the heavy quark
		constexpr uint nl_charm = DIST_C - 1;
		constexpr uint nl_bottom = DIST_B - 1;
		
		std::vector<ArrayGrid> subpdfs(20, ArrayGrid(_grid.size()));
		// charm
		if (_alpha_s.nff() >= DIST_C) {
			double L = std::log(mc2/qf2);
			
			for (OpMatElemCustom* ome : {&_a1hg, &_a2hq, &_a2hg, &_a3hq, &_a3hg})
				ome->update(L, nl_charm);

			ConvolutionKernel a1hg = _grid.buildKernel(_a1hg);
			ConvolutionKernel a2hq = _grid.buildKernel(_a2hq);
			ConvolutionKernel a2hg = _grid.buildKernel(_a2hg);
			ConvolutionKernel a3hq = _grid.buildKernel(_a3hq);
			ConvolutionKernel a3hg = _grid.buildKernel(_a3hg);

			for (uint k=0; k<_grid.size(); ++k) {
				double ftilde1 = 0.5*as*a1hg.apply(_F[0], k);
				double ftilde2 = 0.5*as2*(
					 a2hq.apply(_F[31], k) +
					 a2hg.apply(_F[0], k)
				);
				double ftilde3 = 0.5*as3*(
					 a3hq.apply(_F[31], k) +
					 a3hg.apply(_F[0], k)
				);

				// here, we store all possible pieces of the subtraction PDFs
				// each term in the series, ftilde1-3, 1 containing the NLO OME,
				// 2 the NNLO, and 3 the N3LO
				// then we store the actual full subtraction PDFs,
				// the LO coming from ftilde1 (meaning ftildeLO is just ftilde1)
				// NLO from ftilde1 and 2, and NNLO from all three
				// lastly we store the residuals, which are the actual PDF
				// minus the subtraction piece
				// we again do this for each piece order by order
				// as well as the full terms

				subpdfs[0][k] = ftilde1;                       // ftilde 1
				subpdfs[1][k] = ftilde2;                       // ftilde 2
				subpdfs[2][k] = ftilde3;                       // ftilde 3

				subpdfs[3][k] = ftilde1 + ftilde2;             // ftilde NLO
				subpdfs[4][k] = ftilde1 + ftilde2 + ftilde3;   // ftilde NNLO
			
				subpdfs[5][k] = _F[DIST_C][k] - ftilde1;       // deltaf 1
				subpdfs[6][k] = _F[DIST_C][k] - ftilde2;       // deltaf 2
				subpdfs[7][k] = _F[DIST_C][k] - ftilde3;       // deltaf 3

				subpdfs[8][k] = _F[DIST_C][k] - subpdfs[3][k]; // deltaf NLO
				subpdfs[9][k] = _F[DIST_C][k] - subpdfs[4][k]; // deltaf NNLO
			}
		}
		// bottom
		if (_alpha_s.nff() >= DIST_B) {
		    double L = std::log(mb2/qf2);
			
			for (OpMatElemCustom* ome : {&_a1hg, &_a2hq, &_a2hg, &_a3hq, &_a3hg})
				ome->update(L, nl_bottom);

		    ConvolutionKernel a1hg = _grid.buildKernel(_a1hg);
			ConvolutionKernel a2hq = _grid.buildKernel(_a2hq);
			ConvolutionKernel a2hg = _grid.buildKernel(_a2hg);
			ConvolutionKernel a3hq = _grid.buildKernel(_a3hq);
			ConvolutionKernel a3hg = _grid.buildKernel(_a3hg);
			
			for (uint k=0; k<_grid.size(); ++k) {
				double ftilde1 = 0.5*as*a1hg.apply(_F[0], k);
				double ftilde2 = 0.5*as2*(
					 a2hq.apply(_F[31], k) +
					 a2hg.apply(_F[0], k)
				);
				double ftilde3 = 0.5*as3*(
					 a3hq.apply(_F[31], k) +
					 a3hg.apply(_F[0], k)
				);

				subpdfs[10][k] = ftilde1;                        // ftilde 1
				subpdfs[11][k] = ftilde2;                        // ftilde 2
				subpdfs[12][k] = ftilde3;                        // ftilde 3

				subpdfs[13][k] = ftilde1 + ftilde2;              // ftilde NLO
				subpdfs[14][k] = ftilde1 + ftilde2 + ftilde3;    // ftilde NNLO
			
				subpdfs[15][k] = _F[DIST_B][k] - ftilde1;        // deltaf 1
				subpdfs[16][k] = _F[DIST_B][k] - ftilde2;        // deltaf 2
				subpdfs[17][k] = _F[DIST_B][k] - ftilde3;        // deltaf 3

				subpdfs[18][k] = _F[DIST_B][k] - subpdfs[13][k];  // deltaf NLO
				subpdfs[19][k] = _F[DIST_B][k] - subpdfs[14][k];  // deltaf NNLO
			}
		}

		return subpdfs;
	} // calculateSubtractionPDFs()
	
} // namespace Candia2
