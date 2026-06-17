
/**
 * py.cpp:  Python bindings (using nanobind)
 */


#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/complex.h>
#include <nanobind/eigen/dense.h>
// headers for classes and functions to expose to Python
#include "version.h"
#include "options.h"
#include "formatstring.h"

namespace nb = nanobind;
using namespace nanobind::literals;

void python_print(const std::string& s)
{
    nb::print(s.c_str());
}

void python_checkSignals()
{
    if (PyErr_CheckSignals() != 0)
        throw nb::python_error();
}


NB_MODULE(CavityTFIMPhotonCounting, m) {
    m.doc() = "CavityTFIMPhotonCounting --  library for fast g2 calculations for the cavity transverse-field Ising model";

    // Version
    m.def("version", &version, "Display version information.");

    // Global options
    nb::class_<Options>(m, "Options")
        .def_rw_static("Verbosity", &Options::Verbosity, "Verbosity level for computationally-intensive routines. Set to zero to disable messages.")
        .def_rw_static("Epsilon", &Options::Epsilon, "Sets the minimum normed difference beyond which two values are taken to be equal. If |x-y| < epsilon, then x and y are considered equal.")
        ;

    // class definitions go here...
}
