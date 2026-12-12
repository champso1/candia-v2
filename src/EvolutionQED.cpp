// EvolutionThread.cpp

#include "Candia-v2/Candia.hpp"
#include "Candia-v2/ArrayGrid.hpp"
#include "Candia-v2/Common.hpp"
#include "Candia-v2/Math.hpp"

#include <cmath>
#include <functional>

namespace Candia2
{
	void DGLAPSolver::evolveQED(
		std::reference_wrapper<std::vector<ArrayGrid>> arr_singlet,
		std::reference_wrapper<std::vector<ArrayGrid>> arr_ns,
		double L0QED, double L0QCD)
	{
		log(LOG_DEBUG, "DGLAP", "Performing the evolution with QED effects");
		auto const& alphaqed = _alpha_qed.value();

		// qcd kernels
		auto& p0ns = getKernel(ExprName::P0ns);
		auto& p0qq = getKernel(ExprName::P0qq);
		auto& p0qg = getKernel(ExprName::P0qg);
		auto& p0gq = getKernel(ExprName::P0gq);
		auto& p0gg = getKernel(ExprName::P0gg);

		// qed kernels
		auto& p0ff = getKernel(ExprName::P0ff);
		auto& p0uu = getKernel(ExprName::P0uu);
		auto& p0dd = getKernel(ExprName::P0dd);
		auto& p0ll = getKernel(ExprName::P0ll);
		auto& p0fy = getKernel(ExprName::P0fy);
		auto& p0yf = getKernel(ExprName::P0yf);
		auto& p0yy = getKernel(ExprName::P0yy);

		auto deltaud = static_cast<uint>(QEDPartonIndices::DELTAUD);
		auto sigma = static_cast<uint>(QEDPartonIndices::SIGMA);
		auto gluon = static_cast<uint>(QEDPartonIndices::G);
		auto photon = static_cast<uint>(QEDPartonIndices::PHOTON);
		auto sigmal = static_cast<uint>(QEDPartonIndices::SIGMAL);
		std::array s_dists{deltaud, sigma, gluon, photon, sigmal};

		// most of these are zero with our initial conditions
		// but I wanted to go ahead and add all of them so that
		// once the initial conditions allow non-vanishing valence lepton distributions
		// i won't forget
		std::array ns_dists{
			std::vector{
				static_cast<uint>(QEDPartonIndices::UV),
				static_cast<uint>(QEDPartonIndices::CV),
				static_cast<uint>(QEDPartonIndices::DELTAUC),
			},
			std::vector{
				static_cast<uint>(QEDPartonIndices::DV),
				static_cast<uint>(QEDPartonIndices::SV),
				static_cast<uint>(QEDPartonIndices::BV),
				static_cast<uint>(QEDPartonIndices::DELTADS),
				static_cast<uint>(QEDPartonIndices::DELTASB),
			},
			std::vector{
				static_cast<uint>(QEDPartonIndices::EV),
				static_cast<uint>(QEDPartonIndices::MUV),
				static_cast<uint>(QEDPartonIndices::TAUV),
				static_cast<uint>(QEDPartonIndices::DELTAL2),
				static_cast<uint>(QEDPartonIndices::DELTAL3),	
			}
		};
		std::array ns_splitfuncs{
			p0uu,p0dd,p0ll
		};
		std::array ns_do_qcd{
			true,true,false
		};
		auto num_ns_splitfunc_options = ns_splitfuncs.size();

		log(LOG_DEBUG, "DGLAPSolver::evolveQED()", "Copying to evolution distributions.");
		for (uint j : s_dists)
			std::ranges::copy(_S_QED2(j,0), arr_singlet.get()[j].begin());
		for (uint j : ns_dists | std::views::join)
			std::ranges::copy(_A_QED(j,0,0), arr_ns.get()[j].begin());

		// for nf=4, we have an equal number of up/down quarks
		// so the numerator, Nup-Ndown = 0, and deltaNf = 0
		double deltaNf = static_cast<double>(alphaqed.numUp()-alphaqed.numDown())/_nf;
		double beta0qcd = _alpha_s.beta0();
		double beta0qed = alphaqed.beta0();
		constexpr double cp = 0.5*((2./3.)*(2./3.) + (-1./3.)*(-1./3.));
		constexpr double cm = 0.5*((2./3.)*(2./3.) - (-1./3.)*(-1./3.));
		double fac_qcd = -2.0/beta0qcd;
		double fac_qed = -2.0/beta0qed;

		log(LOG_DEBUG, "evolveQED()", "{:>10} = {: }", "deltaNf", deltaNf);
		log(LOG_DEBUG, "evolveQED()", "{:>10} = {: }", "beta0QED", beta0qed);
		log(LOG_DEBUG, "evolveQED()", "{:>10} = {: }", "beta0QCD", beta0qcd);
		log(LOG_DEBUG, "evolveQED()", "{:>10} = {: }", "cp", cp);
		log(LOG_DEBUG, "evolveQED()", "{:>10} = {: }", "cm", cm);
		log(LOG_DEBUG, "evolveQED()", "{:>10} = {: }", "fac_qcd", fac_qcd);
		log(LOG_DEBUG, "evolveQED()", "{:>10} = {: }", "fac_qed", fac_qed);


		// singlet
		{

			// rhos depend only on a0 and as0
			// so we fill them in all at once before anything else
		    ArrayGrid rho(_iterations);
			double rho0 = _alphaqed0/_alpha0;
			rho[0] = rho0;
			double b = beta0qed/beta0qcd;
			for (uint k=0; k<_iterations-1; ++k) {
				double sum_piece = 0.0;
				for (uint l=0; l<=k; ++l)
					sum_piece += binom(k,l)*rho[l]*rho[k-l];
				rho[k+1] = b*sum_piece - rho[k];
			}

			log(LOG_DEBUG, "evolveQED()", "rho array: {}", vec_to_str2(rho));
			
		    for (uint n=1; n<_iterations; n++) {
				auto pows = std::pow(L0QCD,n)/factorial(n);

				// QCD piece
				// simply P^{(0)}_{QCD} \otimes C_{n-1}
				grid_loop([&](uint k) {
					double deltaud_res = 
						p0qq.apply(_S_QED2(deltaud,n-1), k) +
						0 +
						deltaNf*p0qg.apply(_S_QED2(gluon,n-1), k) +
						0 +
						0;
					double sigma_res = 
						0 +
						p0qq.apply(_S_QED2(sigma,n-1), k) +
						p0qg.apply(_S_QED2(gluon,n-1), k) +
						0 +
						0;
					double gluon_res =
						0 +
						p0gq.apply(_S_QED2(sigma,n-1), k) +
						p0gg.apply(_S_QED2(gluon,n-1), k) +
						0 +
						0;
								
					_S_QED2(deltaud,n,k) += fac_qcd*deltaud_res;
					_S_QED2(sigma,n,k)   += fac_qcd*sigma_res;
					_S_QED2(gluon,n,k)   += fac_qcd*gluon_res;
					_S_QED2(photon,n,k)  += 0; // obviously
					_S_QED2(sigmal,n,k)  += 0; // obviously
				});


				// QED piece
				// this one is a sum from k -> n-1 (inclusive)
				// of P^{(0)}_{QED} \otimes C_{n-1-k}
				{
					for (uint l=0; l<=n-1; ++l) {
						double fac = rho[l]*binom(n-1,l);
						grid_loop([&](uint k) {
							double deltaud_res = fac*(
								cp*p0ff.apply(_S_QED2(deltaud,n-1-l), k) +
								cm*p0ff.apply(_S_QED2(sigma,n-1-l),   k) +
								0 +
								2*NC*_nf*(cp*deltaNf + cm)*p0fy.apply(_S_QED2(photon,n-1-l), k) +
								0
							);
							double sigma_res = fac*(
								cm*p0ff.apply(_S_QED2(deltaud,n-1-l), k) +
								cp*p0ff.apply(_S_QED2(sigma,n-1-l),   k) +
								0 +
								2*NC*_nf*(cp + cm*deltaNf)*p0fy.apply(_S_QED2(photon,n-1-l), k) +
								0
							);
							double photon_res = fac*(
								cm*p0yf.apply(_S_QED2(deltaud,n-1-l), k) +
								cp*p0yf.apply(_S_QED2(sigma,n-1-l), k) +
								0 +
								-3.0/4.0*beta0qed*p0yy.apply(_S_QED2(photon,n-1-l), k) +
								p0yf.apply(_S_QED2(sigmal,n-1-l), k)
							);
							double sigmal_res = fac*(
								0 +
								0 +
								0 +
								2.0*_nl*p0fy.apply(_S_QED2(photon,n-1-l), k) +
								p0ff.apply(_S_QED2(sigmal,n-1-l), k)
							);

							_S_QED2(deltaud,n,k) += fac_qcd*deltaud_res;
							_S_QED2(sigma,n,k)   += fac_qcd*sigma_res;
							_S_QED2(gluon,n,k)   += 0; // obviously
							_S_QED2(photon,n,k)  += fac_qcd*photon_res;
							_S_QED2(sigmal,n,k)  += fac_qcd*sigmal_res;
						});
					}
				}
				grid_loop([&](uint k) {
					for (uint j : s_dists)
						arr_singlet.get()[j][k] += _S_QED2(j,n,k)*pows;
				});
			}
		}
		
		// non-singlet
		{
		    for (uint i=0; i<num_ns_splitfunc_options; ++i) {
				auto const& dists = ns_dists[i];
				auto& p0ff = ns_splitfuncs[i];
				bool do_qcd = ns_do_qcd[i];

				for (uint j : dists) {
					for (uint s=1; s<_iterations; s++) {
						if (do_qcd) {
							for (uint n=1; n<=s; n++) {
								double pows = std::pow(L0QCD,n)*std::pow(L0QED,s-n)/factorial(n)/factorial(s-n);
								grid_loop([&](uint k) {
									_A_QED(j,1,n,k) = fac_qcd*p0ns.apply(_A_QED(j,0,n-1), k);
									arr_ns.get()[j][k] += _A_QED(j,1,n,k)*pows;
								});
							}
						}

						{
							uint n = 0;
							double pows = std::pow(L0QCD,n)*std::pow(L0QED,s-n)/factorial(n)/factorial(s-n);
							grid_loop([&](uint k) {
								_A_QED(j,1,n,k) = fac_qed*p0ff.apply(_A_QED(j,0,n), k);
								arr_ns.get()[j][k] += _A_QED(j,1,n,k)*pows;
							});
						}
				
						for (uint n=0; n<=s; ++n)
							std::ranges::copy(_A_QED(j,1,n), _A_QED(j,0,n).begin());
					}
				}
			}
		}
	}
}
