/**
 *  @file Common.hpp
 *  @brief Contains type definitions, constants, logging, and other misc definitions.
 */

#pragma once

#include <functional>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>
#include <numbers>
#include <format>
#include <iostream>
#include <sstream>
#include <iterator>
#include <ranges>
#include <mutex>
#include <string_view>
#include <array>
#include <filesystem>
#include <fstream>
#include <stdexcept>

using uint = unsigned;

#define NUM_SINGLET_THREADS 8

namespace Candia2
{
	/**
	*  @defgroup constants Constants
	*  @{
	*/
	constexpr double CF      = 4.0/3.0;
	constexpr double CF2     = CF*CF;
	constexpr double CF3     = CF2*CF;
	constexpr double CF4     = CF3*CF;
	constexpr double NC      = 3.0;
	constexpr double NC2     = NC*NC;
	constexpr double NC3     = NC2*NC;
	constexpr double TR      = 0.5;
	constexpr double MZ      = 91.1876;
	constexpr double PI      = std::numbers::pi;
	constexpr double TWOPI   = 2.0*PI;
	constexpr double PI_2    = PI*PI;
	constexpr double PI_3    = PI_2*PI;
	constexpr double PI_4    = PI_3*PI;
	constexpr double PI_6    = PI_4*PI_2;
	constexpr double Zeta2   = PI*PI/6.0;
	constexpr double Zeta3   = 1.2020569031595942854;
	constexpr double Zeta3_2 = Zeta3*Zeta3;
	constexpr double Zeta4   = PI_4/90.0;
	constexpr double Zeta5   = 1.0369277551433699263;
	constexpr double Zeta6   = PI_6/945.0;
	constexpr double Zeta7   = 1.0083492773819228268;
	constexpr double d4FF    = 5.0/36.0*NC;
	constexpr std::array<double,6> Q_QUARK{2.0/3.0, -1.0/3.0, -1.0/3.0, 2.0/3.0, -1.0/3.0, 2.0/3.0};
	constexpr double QUP2 = (2.0/3.0)*(2.0/3.0);
	constexpr double QDOWN2 = (-1.0/3.0)*(-1.0/3.0);
	constexpr double MTAU = 1.777;
	constexpr double ALPHAQED_MTAU = 1.0/133.4;
	/** @} */

	// TODO: these really should probably be removed
	// DISTS is now StandardPartonIndices::Count
	// (more verbose, but it won't need to be manually changed ever)
	// DEFUALT_{ITERATIONS,TRUNC_IDX} aren't really
	// INTERP_POINTS is very tricky actually, but ideally it would be configurable.
	/**
	*  @defgroup defaults Program Defaults
	*  @{
	*/
	constexpr const uint DISTS = 37;
	constexpr const uint INTERP_POINTS = 4;
	constexpr const uint DEFAULT_ITERATIONS = 10;
	constexpr const uint DEFAULT_TRUNC_IDX = 5;
	/** @{ */

	/**
	 *  @brief enumeration providing convenient access to output PDF array for pure QCD evolution (at the cost of code verbosity)
	 */
	enum class StandardPartonIndices : uint
	{
		G=0,
		U,
		D,
		S,
		C,
		B,
		T,
		UB,
		DB,
		SB,
		CB,
		BB,
		TB,
		UM,
		DM,
		SM,
		CM,
		BM,
		TM,
		UP,
		DP,
		SP,
		CP,
		BP,
		TP,
		QM,
		QNSP2,
		QNSP3,
		QNSP4,
		QNSP5,
		QNSP6,
		QP,
		QNSM2,
		QNSM3,
		QNSM4,
		QNSM5,
		QNSM6,
		COUNT,
	};

	/**
	 *  @brief enumeration providing convenient access to output PDF array for QCD&QED evolution (at the cost of code verbosity)
	 */
	enum class QEDPartonIndices : uint
	{
		G=0,
		U,
		D,
		S,
		C,
		B,
		T,
		UB,
		DB,
		SB,
		CB,
		BB,
		TB,
		UV,
		DV,
		SV,
		CV,
		BV,
		TV,
		PHOTON,
		EP,
		MUP,
		TAUP,
		EV,
		MUV,
		TAUV,
		DELTADS,
		DELTAUC,
		DELTASB,
		DELTACT,
		DELTAUD,
		SIGMA,
		DELTAL2,
		DELTAL3,
		SIGMAL,
		COUNT,
	};


	// colors for printing to the terminal
	inline constexpr char const* ANSI_COLOR_RED =         "\x1b[31m";
	inline constexpr char const* ANSI_COLOR_GREEN =       "\x1b[32m";
	inline constexpr char const* ANSI_COLOR_YELLOW =      "\x1b[33m";
	inline constexpr char const* ANSI_COLOR_BLUE =        "\x1b[34m";
	inline constexpr char const* ANSI_COLOR_MAGENTA =     "\x1b[35m";
	inline constexpr char const* ANSI_COLOR_CYAN =        "\x1b[36m";
	inline constexpr char const* ANSI_COLOR_RESET =       "\x1b[0m";
	inline constexpr char const* ANSI_LINEFEED_CLEAR =    "\033[2K";
	inline constexpr auto ANSI_LINEFEED_UP   = [](uint count){ return std::format("\033[{}F", count); };
	inline constexpr auto ANSI_LINEFEED_DOWN = [](uint count){ return std::format("\033[{}E", count); };
	inline constexpr std::string_view loading_block("█");

	
	/** Enum for defining a set of standard logging types. */
	enum LogType : int
	{
		LOG_NONE = -1,
		LOG_DEBUG,
		LOG_INFO,
		LOG_WARNING,
		LOG_ERROR,
		LOG_ERROR_NOQUIT,
		LOG_THREAD,
		LOG_NUM_LOG_TYPES
	};
	inline std::array<std::string_view, LOG_NUM_LOG_TYPES> log_string_reps{
		"DEBUG",
		"INFO",
		"WARNING",
		"ERROR",
		"ERROR",
		"THREAD"};
	inline std::array<std::string_view, LOG_NUM_LOG_TYPES> log_string_colors{
		ANSI_COLOR_GREEN,
		ANSI_COLOR_RESET,
		ANSI_COLOR_YELLOW,
		ANSI_COLOR_RED,
		ANSI_COLOR_RED,
		ANSI_COLOR_CYAN};

	/** @brief struct to store flags/options for logging */
	struct LogOptions final
	{
		int verbosity{LOG_INFO}; //!< anything equal to or above (in terms of priority) is displayed, everything else isn't
		bool use_log_output_stream{false}; //!< switch for whether we are logging to another output stream, like a file
		std::reference_wrapper<std::ostream> log_output_stream{std::ref(std::cerr)}; //!< actual output stream. only used if @a use_log_output_stream is true
	};
	/** @brief global options struct */
	inline LogOptions _log_options{};
	/** @brief returns the global options for setting values */
	inline LogOptions& getLogOptions() { return _log_options; }

	/** @brief Exception thrown for unrecoverable errors, i.e. every message logged with @a LOG_ERROR */
	class Error : public std::runtime_error
	{
	public:
		using std::runtime_error::runtime_error;
	};

	/**
	 *  @brief Prints a message to standard out and possibly an additional stream with a nice prefix.
	 *  @param log_type a type as in the enum @a LogType
	 *  @param prefix an identifier of some kind to include within the message, often a function name
	 *  @param fmt_string the format string of the log message, as used in std::format
	 *  @param args args used to format the string, as used in std::format
	 *  @throws Error if @a log_type is @a LOG_ERROR (regardless of the verbosity)
	 */
	template <typename... TArgs>
	void log(int log_type, std::string_view prefix, std::format_string<TArgs...> fmt_string, TArgs&& ...args)
	{
		int verbosity = getLogOptions().verbosity;
		bool shown = verbosity != LOG_NONE
			// we treat LOG_THREAD identical to LOG_INFO so we must handle that
			&& !(log_type == LOG_THREAD && verbosity > LOG_INFO)
			&& log_type >= verbosity;
		if (!shown && log_type != LOG_ERROR)
			return;

		std::string log_text = std::vformat(fmt_string.get(), std::make_format_args(args...));
		if (shown) {
			std::string all_text = std::format("{}[{}] {}: {}{}\n",
				log_string_colors[log_type], log_string_reps[log_type], prefix, log_text, ANSI_COLOR_RESET);
			if (getLogOptions().use_log_output_stream)
				getLogOptions().log_output_stream.get() << all_text;
			std::cout << all_text;
		}

		if (log_type == LOG_ERROR)
			throw Error(std::format("{}: {}", prefix, log_text));
	}

	/**
	 *  @brief A simple wrapper for printing to standard out and possibly an additional stream.
	 *  @param fmt_string the format string of the log message, as used in std::format
	 *  @param args args used to format the string, as used in std::format
	 */
	template <typename... TArgs>
	void log(std::format_string<TArgs...> fmt_string, TArgs&&... args)
	{
		if (getLogOptions().verbosity == LOG_NONE || getLogOptions().verbosity > LOG_INFO)
			return;
		
		std::string log_text = std::vformat(fmt_string.get(), std::make_format_args(args...));
		if (getLogOptions().use_log_output_stream)
			getLogOptions().log_output_stream.get() << log_text;
		std::cout << log_text;
	}

	inline std::unordered_map<uint, uint> log_threads_line_offset{};
	inline std::mutex log_threads_mutex; //!< guards @a log_threads_line_offset and the threaded progress output
	inline void registerThreadLogs(std::vector<uint> const& ids)
	{
		if (getLogOptions().verbosity == LOG_NONE || getLogOptions().verbosity > LOG_INFO)
			return;

		std::lock_guard<std::mutex> guard{log_threads_mutex};
		for (uint i=0; i<ids.size(); ++i) {
			log_threads_line_offset[ids[i]] = ids.size()-i;
			std::cout << '\n';
		}
	}
	/**
	 *  @brief Prints messages to standard out for threaded iterations in a nice way that doesn't flood stdout
	 *  @param thread_idx used in threaded printing, 
	 *  @param val the i in i/j, for the iteration count
	 *  @param end the j in i/j, for the iteration count
	 *  @param prefix an identifier of some kind to include within the message, often a function name
	 */
	template <typename... TArgs>
	void logThreadIterations(uint thread_idx, uint val, uint end, std::string_view prefix)
	{
		if (getLogOptions().verbosity == LOG_NONE || getLogOptions().verbosity > LOG_INFO)
			return;
		
		auto log_type = LOG_THREAD;

		uint count{};
		{
			std::lock_guard<std::mutex> guard{log_threads_mutex};
			if (auto it = log_threads_line_offset.find(thread_idx); it != log_threads_line_offset.end())
				count = it->second;
		}
		auto ansi_jump_up   = ANSI_LINEFEED_UP(count);
		auto ansi_jump_down = ANSI_LINEFEED_DOWN(count);
		double ratio = static_cast<double>(val)/static_cast<double>(end);
		int num_blocks = static_cast<int>(ratio*50.0);
		std::string blocks{};
		for (int i=0; i<num_blocks; ++i)
			blocks += std::string(loading_block);

		std::string all_text = std::format("{}[{}] {}: [{}] Iteration {:0>2}/{} ({: >3}%) [{: <50}]",
			log_string_colors[log_type],
			log_string_reps[log_type], prefix,
			thread_idx, val, end, static_cast<uint>(ratio*100.0),
			blocks,
			ANSI_COLOR_RESET);
		if (getLogOptions().use_log_output_stream)
			getLogOptions().log_output_stream.get() << all_text;

		{
			std::lock_guard<std::mutex> guard{log_threads_mutex};

			std::cout << ansi_jump_up << ANSI_LINEFEED_CLEAR
					  << all_text << std::flush
					  << ansi_jump_down << std::flush;
		}
	}

	inline void startLogIterations(){ return; }
	inline void endLogIterations()
	{
		if (getLogOptions().verbosity == LOG_NONE || getLogOptions().verbosity > LOG_INFO)
			return;
		
		std::cout << '\n';
	}
	/**
	 *  @brief Prints messages to standard out for iterations in a nice way that doesn't flood stdout
	 *  @param val the i in i/j, for the iteration count
	 *  @param end the j in i/j, for the iteration count
	 *  @param prefix an identifier of some kind to include within the message, often a function name
	 */
	template <typename... TArgs>
	void logIterations(uint val, uint end, std::string_view prefix)
	{
	    if (getLogOptions().verbosity == LOG_NONE || getLogOptions().verbosity > LOG_INFO)
			return;
		
		auto log_type = LOG_INFO;

		double ratio = static_cast<double>(val)/static_cast<double>(end);
		int num_blocks = static_cast<int>(ratio*50.0);
		std::string blocks{};
		for (int i=0; i<num_blocks; ++i)
			blocks += loading_block;

		std::string all_text = std::format("\r{}[{}] {}: Iteration {:0>2}/{} ({: >3}%) [{: <50}]{}",
			log_string_colors[log_type],
			log_string_reps[log_type], prefix,
			val, end, static_cast<uint>(ratio*100.0),
			blocks,
			ANSI_COLOR_RESET);
		if (getLogOptions().use_log_output_stream)
			getLogOptions().log_output_stream.get() << all_text;
		std::cout << all_text << std::flush;
	}

	template <typename... TArgs>
	void ensure(bool stmnt, std::format_string<TArgs...> fmt_string, TArgs&&... args)
	{
		if (!stmnt)
			log(LOG_ERROR, "ASSERT", fmt_string, std::forward<TArgs>(args)...);
	}

	/**
	 *  @brief a concept to require that a type is a range or a view, i.e. a generic container of values
	 */
	template <typename TContainer>
	concept RangeContainer = std::ranges::range<TContainer> || std::ranges::view<TContainer>;

	/**
	 *  @brief Returns a string with the values of the container separated by a comma and a space
	 *  @param vec The vector to turn into a string
	 */
	template <RangeContainer TContainer>
	std::string vec_to_str(TContainer const& vec, std::string const& delim=", ")
	{
		using value_type = decltype(*std::ranges::begin(vec));
		std::ostringstream ss{};
		std::ranges::copy(vec, std::ostream_iterator<value_type>(ss, delim.c_str()));
		return ss.str();
	}

	/**
	 *  @brief Returns a string with the values of the container separated by a comma and a space
	 *  @param vec The vector to turn into a string
	 *  this version, opposed to the @a vec_to_str, will not leave a trailing delimiter
	 */
	template <RangeContainer TContainer>
	std::string vec_to_str2(TContainer const& vec, std::string const& delim=", ")
	{
	    std::ostringstream ss{};
		auto it = std::ranges::begin(vec);
		auto end = std::ranges::end(vec);

		ss << std::setprecision(10) << std::scientific;
		if (it != end) {
			ss << *it;
			++it;
		}

		for (; it != end; ++it)
			ss << delim << *it;

		return ss.str();
	}

	extern thread_local int thread_index;
	inline void initializeThreadIndex(int index)
	{
		thread_index = index;
	}

	/**
	 *  @brief returns a string of the file contents
	 */
	inline std::string read_file(std::filesystem::path const& filepath)
	{
		if (!std::filesystem::exists(filepath))
			log(LOG_ERROR, "read_file()", "Failed to open file '{}'", filepath.string());

		std::ifstream infile(filepath);
		return std::string(
			std::istreambuf_iterator<char>(infile),
			std::istreambuf_iterator<char>{});
	}


	template <typename T, uint... N>
	constexpr T _power_impl(T in, std::integer_sequence<uint,N...>)
	{
		return (((void)N, in) * ...);
	}
	
	template <uint N, typename T>
	constexpr T power(T in)
	{
		if constexpr (N == 1)
			return in;
		return _power_impl(in, std::make_integer_sequence<uint,N>{});
	}
	
}; // namespace Candia2
