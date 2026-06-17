/**
 * formatstring.h:  type-safe string formatting
 */

#pragma once
#include <sstream>
#include <stdexcept>
#include <vector>
#include <concepts>
#include <bit>

template <typename T> concept HasToString = requires(T t) {
    {t.toString()} -> std::same_as<std::string>;
};

template <HasToString T> inline std::ostream& operator <<(std::ostream& s, const T& t)
{
    return s << t.toString();
}

namespace detail
{
    template <typename T>
    inline void _format_string_print(std::ostringstream& o, const std::vector<T>& v)
    {
        o << '[';
        for (size_t i = 0; i < v.size(); ++i)
        {
            if (i > 0)
                o << ", ";
            o << v[i];
        }
        o << ']';
    }

    template <typename T>
    inline void _format_string_print(std::ostringstream& o, const T& v)
    {
        o << v;
    }

    inline void _format_string(std::ostringstream& o) {}
    template <typename T, class ... Args>
    inline void _format_string(std::ostringstream& o, T a1, Args... args)
    {
        _format_string_print(o, a1);
        _format_string(o, args...);
    }
}

/// string formatting: call as format_string("abc",1,"def",5.3, ... )
template <class ... Args>
inline std::string format_string(Args... args)
{
    std::ostringstream o;
    detail::_format_string(o, args...);
    return o.str();
}

/// exception string formatting
template <class ... Args>
inline std::runtime_error runtime_errorF(Args... args)
{
    return std::runtime_error(format_string(args...));
}
template <class ... Args>
inline std::invalid_argument invalid_argumentF(Args... args)
{
    return std::invalid_argument(format_string(args...));
}
template <class ... Args>
inline std::out_of_range out_of_rangeF(Args... args)
{
    return std::out_of_range(format_string(args...));
}
template <class ... Args>
inline std::logic_error logic_errorF(Args... args)
{
    return std::out_of_range(format_string(args...));
}

// print information to Python's terminal (e.g. Jupyter)
extern void python_print(const std::string& s);

// check for Python signals (e.g. CTRL+C)
extern void python_checkSignals();

// print formatted information to Python's terminal (e.g. Jupyter)
template <class ... Args>
inline void python_print(Args... args)
{
    python_print(format_string(args...));
}
