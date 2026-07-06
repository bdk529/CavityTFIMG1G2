#pragma once

#include <Eigen/Dense>
#include <complex>
#include <string>
#include <utility>
#include <vector>

// MatInfo mirrors the dict returned by getMatInfo(): per-sector lists of 4x4 blocks.
struct MatInfo {
    std::vector<Eigen::MatrixXcd> even;
    std::vector<Eigen::MatrixXcd> odd;
};

// Per-sector data produced by getEigenInfo().
// exEs[i] holds the 4 excitation energies of block i (eigenvalues minus block ground energy).
// evs[i] holds the 4x4 eigenvector matrix for block i (columns are eigenvectors, ascending order).
struct SectorEigenInfo {
    double baseE;
    std::vector<Eigen::VectorXd>  exEs;
    std::vector<Eigen::MatrixXcd> evs;
    int targetParity;
};

struct EigenInfo {
    SectorEigenInfo even;
    SectorEigenInfo odd;
    double gsEnergy;
};

// One eigenstate: total energy, which sector it lives in, and the per-block eigenstate index.
struct State {
    double en;
    std::string sector;
    std::vector<int> positions;
};

// ---------------------------------------------------------------------------
// Overlap tree structures (used by preCalcGInfo / calcJWG1G2)
// ---------------------------------------------------------------------------

// One node in the overlap tree: the excitation energy, inner-product amplitude,
// eigenstate index, and the next level of overlaps (empty at the leaf level).
struct OverlapNode {
    double                   exE;
    std::complex<double>     overlap;
    int                      pos;
    std::vector<OverlapNode> children;
};

// OverlapTree: all non-negligible overlap nodes for one (block, eigenstate) pair.
using OverlapTree = std::vector<OverlapNode>;

// SectorOverlaps[block_idx][eigenstate_0..3] = OverlapTree
using SectorOverlaps = std::vector<std::vector<OverlapTree>>;

struct AllOverlaps {
    SectorOverlaps even;
    SectorOverlaps odd;
};

// Energy offsets for one parity sector (relative to base state).
struct SectorEs {
    double E1;   // eigenInfo1 sector base energy
    double E2;   // eigenInfo2 sector base energy
};

struct AllEs {
    double DExp; // <GS | D perturbation | GS>
    SectorEs even;
    SectorEs odd;
};

// ---------------------------------------------------------------------------

class TFIMModel {
public:
    // H = -2J Sx Sx - h Sz  (Jordan-Wigner exact solution)
    static std::vector<Eigen::MatrixXcd> getMats(int N, double J, double h,
                                                  const std::string& sector);
    static MatInfo     getMatInfo(int N, double J, double h);
    static EigenInfo   getEigenInfo(int N, double J, double h);
    static std::vector<State> getStateInfoToCutoff(const EigenInfo& eigenInfo,
                                                    double maxExEnergy);
    static std::complex<double> vdotStates(const State& state1, const EigenInfo& eigenInfo1,
                                            const State& state2, const EigenInfo& eigenInfo2);
    // <state|M|state>
    static std::complex<double> evalMatOnStates(const MatInfo& matInfo,
                                                 const State& state,
                                                 const EigenInfo& eigenInfo);
    // <stateL|M|stateR>
    static std::complex<double> evalMatOnStates(const MatInfo& matInfo,
                                                 const State& stateL,
                                                 const EigenInfo& eigenInfoL,
                                                 const State& stateR,
                                                 const EigenInfo& eigenInfoR);
    // <state|M1 M2|state>
    static std::complex<double> evalMatMatOnStates(const MatInfo& matInfo1,
                                                    const MatInfo& matInfo2,
                                                    const State& state,
                                                    const EigenInfo& eigenInfo);
    // <stateL|M1 M2|stateR>
    static std::complex<double> evalMatMatOnStates(const MatInfo& matInfo1,
                                                    const MatInfo& matInfo2,
                                                    const State& stateL,
                                                    const EigenInfo& eigenInfoL,
                                                    const State& stateR,
                                                    const EigenInfo& eigenInfoR);

    static double calcTotalZ(const EigenInfo& eigenInfo, double T);
    static double calcStatesZ(const std::vector<State>& states, double T);
    static std::vector<State> getStateInfoToZTol(const EigenInfo& eigenInfo,
                                                  double T, double zTol,
                                                  double multiplier = 10.0);

    // Precompute eigeninfos and overlap trees for three Hamiltonians.
    // Returns (allEs, allOverlaps) used by calcJWG1G2.
    static std::pair<AllEs, AllOverlaps> preCalcGInfo(int N, double J, double h, double D);

    // Compute G1 and G2 for one eigenstate using the precomputed overlap tree.
    static std::pair<double, double>
        calcJWG1G2(const State& baseState,
                   const AllEs& allEs, const AllOverlaps& allOverlaps,
                   double wi0, double gamma, double pruningTol,
                   bool printInfo = false);

    // Compute G1 only (skips the G2 DFS entirely).
    static double calcJWG1(const State& baseState,
                            const AllEs& allEs, const AllOverlaps& allOverlaps,
                            double wi0, double gamma, double pruningTol,
                            bool printInfo = false);

    // When true, getStateInfoToZTol prints pool size and Z fraction to the Python terminal.
    static bool printInfo;
};
