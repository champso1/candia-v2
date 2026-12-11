/**
 *  @file OperatorMatrixElements.hpp
 *  @brief Contains the @a OpMatElem class, a derivation of @a Expression, to handle the operator matrix elements.
 */

#pragma once

#include "Candia-v2/Common.hpp"
#include "Candia-v2/Expression.hpp"
#include "Candia-v2/LibomeInterface.hpp"

namespace Candia2
{
	/**
	 *  @brief Class to handle the implementation of the operator matrix elements.
	 */
	class OpMatElem : public Expression
	{
	protected:
		double _lm{0.0}; //!< log(m_h^2/mu_r^2) = -log_mur2_muf2  ** NOTE THE MINUS **
		uint _nf{4};     //!< number of active/massless flavors

		OpMatElem() = default; //!< default constructor
	public:
		virtual ~OpMatElem() = default; //!< default destructor

		/** Updates this OME's value of @a lm and @a nf; call @a preCalc() afterwards */
		inline void update(double lm, uint nf)
		{
			log(LOG_DEBUG, "OME", "Setting L_M = {}, nf = {}", lm, nf);
			_lm = lm;
			_nf = nf;
		}
	};

	/**
	 *  @defgroup nnloopmatelems NNLO Operator Matrix Elements
	 *  @defgroup n3loopmatelems N3LO Operator Matrix Elements
	 */

	/**
	 *  @brief Implements \f$A_{qq,h}^{\mathrm{NS},(2)}\f$
	 *  @ingroup nnloopmatelems
	 */
	class A2ns final : public OpMatElem
	{
	public:
	    double calcRegular(double x) const override;
		double calcPlus() const override;
		double calcDelta() const override;
	};

	/**
	 *  @brief Implements \f$A_{gq,h}^{(2)}\f$
	 *  @ingroup nnloopmatelems
	 */
	class A2gq final : public OpMatElem
	{
		double calcRegular(double x) const override;
	};

	/**
	 *  @brief Implements \f$A_{gg,h}^{(2)}\f$
	 *  @ingroup nnloopmatelems
	 */
	class A2gg final : public OpMatElem
	{
		double calcRegular(double x) const override;
		double calcPlus() const override;
		double calcDelta() const override;
	};

	/**
	 *  @brief Implements \f$A_{hq,h}^{(2)}\f$
	 *  @ingroup nnloopmatelems
	 */
	class A2hq final : public OpMatElem
	{
		double calcRegular(double x) const override;
	};

	/**
	 *  @brief Implements \f$A_{hg,h}^{(2)}\f$
	 *  @ingroup nnloopmatelems
	 */
	class A2hg final : public OpMatElem
	{
		double calcRegular(double x) const override;
	};

	

	/**
	 *  @brief Implements the N3LO operator matrix elements using an underlying libome interface.
	 *  @ingroup n3loopmatelems
	 */
	class OpMatElemN3LO final : public OpMatElem
	{
	public:
		/** Alias for underlying libome type */
		using ome_type = ome::Candia2::candia_ome_type;
	private:
		ome_type _ome; //!< underlying libome interface

	public:
		/** constructs an @a OpMatElemN3LO with the specified libome type */
		OpMatElemN3LO(ome_type const& ome) : _ome{ome} {}
		~OpMatElemN3LO() = default; //!< default deconstructor

		inline double calcRegular(double x) const override
		{
			auto reg = _ome.get_regular().value();
			return reg[3](_lm, _nf, x);
		}
		inline double calcPlus() const override
		{
			if (!_ome.has_plus())
				return 0;

			auto plus = _ome.get_plus().value();
			return plus[3](_lm, _nf, 0.0);
		}
		inline double calcDelta() const override
		{
			if (!_ome.has_delta())
				return 0;

			auto delta = _ome.get_delta().value();
			return delta[3](_lm, _nf);
		}
		

		inline void preCalc() override
		{
			_plus_cache = 0.0;
			_delta_cache = 0.0;
			if (_ome.has_plus()) {
				auto plus = _ome.get_plus().value();
				_plus_cache = plus[3](_lm, _nf, 0.0);
			}
			if (_ome.has_delta()) {
				auto delta = _ome.get_delta().value();
				_delta_cache = delta[3](_lm, _nf);
			}
		}
	};

	
	/**
	 *  @brief class to provide custom, ome-like expression using custom function objects
	 */
	class OpMatElemCustom final : public OpMatElem
	{
	public:
		using reg_function_type = std::function<double(double,double,double)>;
		using plus_function_type = std::function<double(double,double)>;
		using delta_function_type = std::function<double(double,double)>;
	private:
		reg_function_type _reg_func;
		plus_function_type _plus_func;
		delta_function_type _delta_func;
	public:
		OpMatElemCustom(reg_function_type const& reg_func, plus_function_type const& plus_func, delta_function_type const& delta_func)
			: _reg_func{reg_func}, _plus_func{plus_func}, _delta_func{delta_func}
		{}

		inline double calcRegular(double x) const override { return _reg_func(_lm, _nf, x); }
		inline double calcPlus()            const override { return _plus_func(_lm, _nf); }
		inline double calcDelta()           const override { return _delta_func(_lm, _nf); }
	};

};


namespace ome
{
	namespace Candia2
	{
		/**
		 *  @brief loads libome OMEs
		 *
		 *  (definition in LibomeInterface.cpp)
		 *  defining the OMEs as static the way I did before had issues when libome was linked statically
		 *  basically, the objects here were created before libome's, so these objects were just blank
		 *  and providing garbage for the matching
		 *  this function loads them during runtime initialization of stuff, after libome is correctly loaded
		 */
		extern void loadOMEs();
	};
}
