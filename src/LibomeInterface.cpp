#include "Candia-v2/LibomeInterface.hpp"

#include <mutex>

namespace ome
{
	namespace Candia2
	{
		candia_as_plus<double> candia_AggQ_plus;
		candia_as_plus<double> candia_AqqQNSEven_plus;
		candia_as_plus<double> candia_AqqQNSOdd_plus;
		
	    candia_ome_type AggQ;
	    candia_ome_type AgqQ;
	    candia_ome_type AQg;
	    candia_ome_type AqgQ;
	    candia_ome_type AQqPS;
	    candia_ome_type AQqPSs;
	    candia_ome_type AqqQNSEven;
	    candia_ome_type AqqQNSOdd;
	    candia_ome_type AqqQPS;

		static void load_candia_AggQ_plus()
		{
			// AggQ_plus
			candia_AggQ_plus =
				candia_as_plus<double>({
					// AggQ_plus as^2
					candia_logm_plus<double>({
							// AggQ_plus as^2 LM^0
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AggQ_plus as^2 LM^0 NF^0
										candia_plusfunc_coeff<double>({
												12.4444444444444444444444444444
											},0)
									)
								},0),
							// AggQ_plus as^2 LM^1
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AggQ_plus as^2 LM^1 NF^0
										candia_plusfunc_coeff<double>({
												13.3333333333333333333333333333
											},0)
									)
								},0),
							// AggQ_plus as^2 LM^2
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AggQ_plus as^2 LM^2 NF^0
										candia_plusfunc_coeff<double>({
												4.
											},0)
									)
								},0)
						},0),
					// AggQ_plus as^3
					candia_logm_plus<double>({
							// AggQ_plus as^3 LM^0
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AggQ_plus as^3 LM^0 NF^0
										candia_plusfunc_coeff<double>({
												-45.8156678957578840260789330435
											},0)
									),
									candia_plusfunc<double>(
										// AggQ_plus as^3 LM^0 NF^1
										candia_plusfunc_coeff<double>({
												7.66128124559852736484981446015
											},0)
									)
								},0),
							// AggQ_plus as^3 LM^1
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AggQ_plus as^3 LM^1 NF^0
										candia_plusfunc_coeff<double>({
												109.060607383701603749781333153
											},0)
									),
									candia_plusfunc<double>(
										// AggQ_plus as^3 LM^1 NF^1
										candia_plusfunc_coeff<double>({
												20.1481481481481481481481481481
											},0)
									)
								},0),
							// AggQ_plus as^3 LM^2
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AggQ_plus as^3 LM^2 NF^0
										candia_plusfunc_coeff<double>({
												46.8209425690629088271018497788
											},0)
									)
								},0),
							// AggQ_plus as^3 LM^3
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AggQ_plus as^3 LM^3 NF^0
										candia_plusfunc_coeff<double>({
												-23.1111111111111111111111111111
											},0)
									),
									candia_plusfunc<double>(
										// AggQ_plus as^3 LM^3 NF^1
										candia_plusfunc_coeff<double>({
												1.77777777777777777777777777778
											},0)
									)
								},0)
						},0)
				},2);
		}
		static void load_candia_AqqQNSEven_plus()
		{
			candia_AqqQNSEven_plus =
				candia_as_plus<double>({
					// AqqQNSEven_plus as^2
					candia_logm_plus<double>({
							// AqqQNSEven_plus as^2 LM^0
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^2 LM^0 NF^0
										candia_plusfunc_coeff<double>({
												5.53086419753086419753086419753
											},0)
									)
								},0),
							// AqqQNSEven_plus as^2 LM^1
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^2 LM^1 NF^0
										candia_plusfunc_coeff<double>({
												5.92592592592592592592592592593
											},0)
									)
								},0),
							// AqqQNSEven_plus as^2 LM^2
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^2 LM^2 NF^0
										candia_plusfunc_coeff<double>({
												1.77777777777777777777777777778
											},0)
									)
								},0)
						},0),
					// AqqQNSEven_plus as^3
					candia_logm_plus<double>({
							// AqqQNSEven_plus as^3 LM^0
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^3 LM^0 NF^0
										candia_plusfunc_coeff<double>({
												-20.362519064781281789368414686
											},0)
									),
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^3 LM^0 NF^1
										candia_plusfunc_coeff<double>({
												3.40501388693267882882213976007
											},0)
									)
								},0),
							// AqqQNSEven_plus as^3 LM^1
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^3 LM^1 NF^0
										candia_plusfunc_coeff<double>({
												44.7841382610690255348822386031
											},0)
									),
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^3 LM^1 NF^1
										candia_plusfunc_coeff<double>({
												8.95473251028806584362139917695
											},0)
									)
								},0),
							// AqqQNSEven_plus as^3 LM^2
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^3 LM^2 NF^0
										candia_plusfunc_coeff<double>({
												16.8586905245217866392057603955
											},0)
									)
								},0),
							// AqqQNSEven_plus as^3 LM^3
							candia_nf_plus<double>({
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^3 LM^3 NF^0
										candia_plusfunc_coeff<double>({
												-11.4567901234567901234567901235
											},0)
									),
									candia_plusfunc<double>(
										// AqqQNSEven_plus as^3 LM^3 NF^1
										candia_plusfunc_coeff<double>({
												0.79012345679012345679012345679
											},0)
									)
								},0)
						},0)
				},2);
		}
		static void load_candia_AqqQNSOdd_plus()
		{
			candia_AqqQNSOdd_plus =
				candia_as_plus<double>({
						// AqqQNSOdd_plus as^2
						candia_logm_plus<double>({
								// AqqQNSOdd_plus as^2 LM^0
								candia_nf_plus<double>({
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^2 LM^0 NF^0
											candia_plusfunc_coeff<double>({
													5.53086419753086419753086419753
												},0)
										)
									},0),
								// AqqQNSOdd_plus as^2 LM^1
								candia_nf_plus<double>({
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^2 LM^1 NF^0
											candia_plusfunc_coeff<double>({
													5.92592592592592592592592592593
												},0)
										)
									},0),
								// AqqQNSOdd_plus as^2 LM^2
								candia_nf_plus<double>({
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^2 LM^2 NF^0
											candia_plusfunc_coeff<double>({
													1.77777777777777777777777777778
												},0)
										)
									},0)
							},0),
						// AqqQNSOdd_plus as^3
						candia_logm_plus<double>({
								// AqqQNSOdd_plus as^3 LM^0
								candia_nf_plus<double>({
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^3 LM^0 NF^0
											candia_plusfunc_coeff<double>({
													-20.362519064781281789368414686
												},0)
										),
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^3 LM^0 NF^1
											candia_plusfunc_coeff<double>({
													3.40501388693267882882213976007
												},0)
										)
									},0),
								// AqqQNSOdd_plus as^3 LM^1
								candia_nf_plus<double>({
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^3 LM^1 NF^0
											candia_plusfunc_coeff<double>({
													44.7841382610690255348822386031
												},0)
										),
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^3 LM^1 NF^1
											candia_plusfunc_coeff<double>({
													8.95473251028806584362139917695
												},0)
										)
									},0),
								// AqqQNSOdd_plus as^3 LM^2
								candia_nf_plus<double>({
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^3 LM^2 NF^0
											candia_plusfunc_coeff<double>({
													16.8586905245217866392057603955
												},0)
										)
									},0),
								// AqqQNSOdd_plus as^3 LM^3
								candia_nf_plus<double>({
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^3 LM^3 NF^0
											candia_plusfunc_coeff<double>({
													-11.4567901234567901234567901235
												},0)
										),
										candia_plusfunc<double>(
											// AqqQNSOdd_plus as^3 LM^3 NF^1
											candia_plusfunc_coeff<double>({
													0.79012345679012345679012345679
												},0)
										)
									},0)
							},0)
					},2);
		}
	    
		
		/**
		 *  @brief loads libome OMEs
		 *
		 *  (definition in LibomeInterface.cpp)
		 *  defining the OMEs as static the way I did before had issues when libome was linked statically
		 *  basically, the objects here were created before libome's, so these objects were just blank
		 *  and providing garbage for the matching
		 *  this function loads them during runtime initialization of stuff, after libome is correctly loaded
		 *  it's wrapped in a call_once, too, so other concurrent solvers don't reinitialize
		 */
	    void loadOMEs()
		{
			static std::once_flag flag;
			std::call_once(flag, []() {
				load_candia_AggQ_plus();
				load_candia_AqqQNSEven_plus();
				load_candia_AqqQNSOdd_plus();

				AggQ = candia_ome_type(
					AggQ_reg.get_view(),
					candia_AggQ_plus.get_view(),
					AggQ_delta.get_view()
				);
				AgqQ = candia_ome_type(
					AgqQ_reg.get_view(),
					std::nullopt,
					std::nullopt
				);
				AQg = candia_ome_type(
					AQg_reg.get_view(),
					std::nullopt,
					std::nullopt
				);
				AqgQ = candia_ome_type(
					AqgQ_reg.get_view(),
					std::nullopt,
					std::nullopt
				);
				AQqPS = candia_ome_type(
					AQqPS_reg.get_view(),
					std::nullopt,
					std::nullopt
				);

				AQqPSs = candia_ome_type(
					AQqPSs_reg.get_view(),
					std::nullopt,
					std::nullopt
				);
				AqqQNSEven = candia_ome_type(
					AqqQNSEven_reg.get_view(),
					candia_AqqQNSEven_plus.get_view(),
					AqqQNSEven_delta.get_view()
				);
				AqqQNSOdd = candia_ome_type(
					AqqQNSOdd_reg.get_view(),
					candia_AqqQNSOdd_plus.get_view(),
					AqqQNSOdd_delta.get_view()
				);
				AqqQPS = candia_ome_type(
					AqqQPS_reg.get_view(),
					std::nullopt,
					std::nullopt
				);
			});
		}
	}
}
