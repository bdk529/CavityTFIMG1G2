
/**
 * py.cpp:  Python bindings (using nanobind)
 */


#include <nanobind/nanobind.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>
#include <nanobind/eigen/dense.h>
// headers for classes and functions to expose to Python
#include "version.h"
#include "options.h"
#include "formatstring.h"
#include "TFIMModel.h"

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

    // ------------------------------------------------------------------
    // Struct types returned by TFIMModel methods.
    // Defined before TFIMModel so nanobind knows the return types.
    // Fields are read-write to match Python dict access patterns.
    // ------------------------------------------------------------------

    // MatInfo: per-sector lists of 4x4 Hamiltonian blocks.
    // .even and .odd are Python lists of 2-D numpy arrays (complex128).
    nb::class_<MatInfo>(m, "MatInfo")
        .def_rw("even", &MatInfo::even)
        .def_rw("odd",  &MatInfo::odd)
        ;

    // SectorEigenInfo: eigenvalue/eigenvector data for one parity sector.
    // .exEs is a list of 1-D numpy arrays (excitation energies per block).
    // .evs  is a list of 2-D numpy arrays (eigenvector matrices per block).
    nb::class_<SectorEigenInfo>(m, "SectorEigenInfo")
        .def_rw("baseE",        &SectorEigenInfo::baseE)
        .def_rw("exEs",         &SectorEigenInfo::exEs)
        .def_rw("evs",          &SectorEigenInfo::evs)
        .def_rw("targetParity", &SectorEigenInfo::targetParity)
        ;

    // EigenInfo: both sectors plus the ground-state energy.
    nb::class_<EigenInfo>(m, "EigenInfo")
        .def_rw("even",     &EigenInfo::even)
        .def_rw("odd",      &EigenInfo::odd)
        .def_rw("gsEnergy", &EigenInfo::gsEnergy)
        ;

    // State: one eigenstate (energy, sector label, per-block eigenstate indices).
    nb::class_<State>(m, "State")
        .def(nb::init<>())
        .def(nb::init<double, std::string, std::vector<int>>(),
             nb::arg("en"), nb::arg("sector"), nb::arg("positions"))
        .def_rw("en",        &State::en)
        .def_rw("sector",    &State::sector)
        .def_rw("positions", &State::positions)
        ;

    // OverlapNode: one node in the inter-Hamiltonian overlap tree.
    // .children is empty at the leaf level (no further EigenInfos).
    nb::class_<OverlapNode>(m, "OverlapNode")
        .def_rw("exE",      &OverlapNode::exE)
        .def_rw("overlap",  &OverlapNode::overlap)
        .def_rw("pos",      &OverlapNode::pos)
        .def_rw("children", &OverlapNode::children)
        ;

    // SectorEs / AllEs: energy offsets returned by preCalcGInfo.
    nb::class_<SectorEs>(m, "SectorEs")
        .def_rw("E1", &SectorEs::E1)
        .def_rw("E2", &SectorEs::E2)
        ;

    nb::class_<AllEs>(m, "AllEs")
        .def_rw("DExp", &AllEs::DExp)
        .def_rw("even", &AllEs::even)
        .def_rw("odd",  &AllEs::odd)
        ;

    // AllOverlaps: overlap trees for all blocks and eigenstates, both sectors.
    // .even[block][eigenstate] and .odd[block][eigenstate] are OverlapTrees
    // (lists of OverlapNode).
    nb::class_<AllOverlaps>(m, "AllOverlaps")
        .def_rw("even", &AllOverlaps::even)
        .def_rw("odd",  &AllOverlaps::odd)
        ;

    // ------------------------------------------------------------------
    // TFIMModel: JW exact-solution functions for the 1D TFIM.
    // All methods are static; the class is instantiated with TFIMModel()
    // as a lightweight handle following the project convention.
    // ------------------------------------------------------------------
    // All methods are static; def_static() is the correct nanobind binding
    // (def() injects a self argument that static functions don't accept).
    // From Python, static methods can be called on the class or an instance:
    //   TFIMModel.getMatInfo(N, J, h)  or  TFIMModel().getMatInfo(N, J, h)
    nb::class_<TFIMModel>(m, "TFIMModel", "JW 1d TFIM Functions")
        .def(nb::init<>())
        .def_static("getMats", &TFIMModel::getMats,
             "Build the N/2 decoupled 4x4 blocks for one parity sector.",
             nb::arg("N"), nb::arg("J"), nb::arg("h"), nb::arg("sector"))
        .def_static("getMatInfo", &TFIMModel::getMatInfo,
             "Build blocks for both sectors.",
             nb::arg("N"), nb::arg("J"), nb::arg("h"))
        .def_static("getEigenInfo", &TFIMModel::getEigenInfo,
             "Build and diagonalise all blocks and compute parity structure.",
             nb::arg("N"), nb::arg("J"), nb::arg("h"))
        .def_static("getStateInfoToCutoff", &TFIMModel::getStateInfoToCutoff,
             "Return all eigenstates with energy <= gsEnergy + maxExEnergy, sorted by energy.",
             nb::arg("eigenInfo"), nb::arg("maxExEnergy"))
        .def_static("vdotStates", &TFIMModel::vdotStates,
             "Product of per-block inner products <state1|state2>. Returns 0 for cross-sector pairs.",
             nb::arg("state1"), nb::arg("eigenInfo1"), nb::arg("state2"), nb::arg("eigenInfo2"))
        .def_static("evalMatOnStates",
             nb::overload_cast<const MatInfo&, const State&, const EigenInfo&>(
                 &TFIMModel::evalMatOnStates),
             "<state|M|state>",
             nb::arg("matInfo"), nb::arg("state"), nb::arg("eigenInfo"))
        .def_static("evalMatOnStates",
             nb::overload_cast<const MatInfo&, const State&, const EigenInfo&,
                               const State&, const EigenInfo&>(
                 &TFIMModel::evalMatOnStates),
             "<stateL|M|stateR>",
             nb::arg("matInfo"), nb::arg("stateL"), nb::arg("eigenInfoL"),
             nb::arg("stateR"), nb::arg("eigenInfoR"))
        .def_static("evalMatMatOnStates",
             nb::overload_cast<const MatInfo&, const MatInfo&,
                               const State&, const EigenInfo&>(
                 &TFIMModel::evalMatMatOnStates),
             "<state|M1 M2|state>",
             nb::arg("matInfo1"), nb::arg("matInfo2"),
             nb::arg("state"), nb::arg("eigenInfo"))
        .def_static("evalMatMatOnStates",
             nb::overload_cast<const MatInfo&, const MatInfo&,
                               const State&, const EigenInfo&,
                               const State&, const EigenInfo&>(
                 &TFIMModel::evalMatMatOnStates),
             "<stateL|M1 M2|stateR>",
             nb::arg("matInfo1"), nb::arg("matInfo2"),
             nb::arg("stateL"), nb::arg("eigenInfoL"),
             nb::arg("stateR"), nb::arg("eigenInfoR"))
        .def_static("calcTotalZ", &TFIMModel::calcTotalZ,
             "Parity-projected partition function summed over both sectors.",
             nb::arg("eigenInfo"), nb::arg("T"))
        .def_static("calcStatesZ", &TFIMModel::calcStatesZ,
             "Boltzmann sum over a set of states, normalised to states[0].en.",
             nb::arg("states"), nb::arg("T"))
        .def_static("getStateInfoToZTol", &TFIMModel::getStateInfoToZTol,
             "Minimum set of states covering at least (1-zTol) of the total partition function.",
             nb::arg("eigenInfo"), nb::arg("T"), nb::arg("zTol"),
             nb::arg("multiplier") = 10.0)
        .def_static("preCalcGInfo", &TFIMModel::preCalcGInfo,
             "Compute eigeninfos and overlap trees for H(J,h), H(J+D,h), H((J+2D)/2,h/2). "
             "Returns (allEs, allOverlaps) for use with calcJWG1G2.",
             nb::arg("N"), nb::arg("J"), nb::arg("h"), nb::arg("D"))
        .def_static("calcJWG1G2", &TFIMModel::calcJWG1G2,
             "Compute (G1, G2) for one eigenstate using precomputed overlap trees.",
             nb::arg("baseState"), nb::arg("allEs"), nb::arg("allOverlaps"),
             nb::arg("wi0"), nb::arg("gamma"), nb::arg("pruningTol"),
             nb::arg("printInfo") = false)
        .def_static("calcJWG1", &TFIMModel::calcJWG1,
             "Compute G1 only for one eigenstate (skips the G2 DFS entirely).",
             nb::arg("baseState"), nb::arg("allEs"), nb::arg("allOverlaps"),
             nb::arg("wi0"), nb::arg("gamma"), nb::arg("pruningTol"),
             nb::arg("printInfo") = false)
        .def_rw_static("printInfo", &TFIMModel::printInfo,
             "When True, getStateInfoToZTol prints pool size and Z fraction to the Python terminal.")
        ;
    // class definitions go here...
}
