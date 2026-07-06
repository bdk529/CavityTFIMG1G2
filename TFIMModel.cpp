#include "TFIMModel.h"
#include "formatstring.h"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <unordered_map>
#include <utility>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ---------------------------------------------------------------------------
// getMats
// ---------------------------------------------------------------------------
// Builds the N/2 decoupled 4x4 blocks for one parity sector.
// Mirrors modelFnsClean.py::getMats().
std::vector<Eigen::MatrixXcd>
TFIMModel::getMats(int N, double J, double h, const std::string& sector) {
    double kShift = (sector == "even") ? 0.5 : 0.0;
    int numK = N / 2;

    std::vector<Eigen::MatrixXcd> matsByH;
    matsByH.reserve(numK);

    for (int iter = 0; iter < numK; ++iter) {
        double k = 2.0 * M_PI / N * (iter + kShift);

        // k0, k1 are the two momenta paired in this block.
        // The odd sector's first block is special: it pairs k=0 and k=pi.
        double k0, k1;
        if (sector == "odd" && iter == 0) {
            k0 = 0.0;
            k1 = M_PI;
        } else {
            k0 = k;
            k1 = -k;
        }

        double dE0 = -h - J * std::cos(k0);
        double dE1 = -h - J * std::cos(k1);

        // Diagonal: diag(0, dE0, dE1, dE0+dE1) + h*I
        Eigen::MatrixXcd mat = Eigen::MatrixXcd::Zero(4, 4);
        mat(0, 0) = h;
        mat(1, 1) = h + dE0;
        mat(2, 2) = h + dE1;
        mat(3, 3) = h + dE0 + dE1;

        // Off-diagonal couples the (0,3) subspace; purely imaginary -> Hermitian
        std::complex<double> offDiag(0.0, J * std::sin(k0));
        mat(0, 3) = offDiag;
        mat(3, 0) = std::conj(offDiag);

        matsByH.push_back(std::move(mat));
    }
    return matsByH;
}

// ---------------------------------------------------------------------------
// getMatInfo
// ---------------------------------------------------------------------------
MatInfo TFIMModel::getMatInfo(int N, double J, double h) {
    return {getMats(N, J, h, "even"), getMats(N, J, h, "odd")};
}

// ---------------------------------------------------------------------------
// getEigenInfo  (internal helper)
// ---------------------------------------------------------------------------
static SectorEigenInfo processSector(const std::vector<Eigen::MatrixXcd>& mats, bool isOdd) {
    SectorEigenInfo info;
    double baseE    = 0.0;
    int    baseParity = 0;

    for (const auto& mat : mats) {
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(mat);
        const Eigen::VectorXd&  evals = solver.eigenvalues();   // ascending
        const Eigen::MatrixXcd& evecs = solver.eigenvectors();  // columns

        baseE += evals(0);
        info.exEs.push_back(evals.array() - evals(0));
        info.evs.push_back(evecs);

        // Count blocks whose ground-state eigenvector has zero weight on
        // basis states 0 and 3 (i.e., lives entirely in the {1,2} subspace).
        // Matches Python: 0 if abs(evs[0,0])+abs(evs[3,0]) > 0 else 1
        double w = std::abs(evecs(0, 0)) + std::abs(evecs(3, 0));
        if (w <= 0.0) {
            baseParity++;
        }
    }

    info.baseE       = baseE;
    info.targetParity = (baseParity + (isOdd ? 1 : 0)) % 2;
    return info;
}

EigenInfo TFIMModel::getEigenInfo(int N, double J, double h) {
    MatInfo matInfo = getMatInfo(N, J, h);
    EigenInfo info;
    info.even     = processSector(matInfo.even, false);
    info.odd      = processSector(matInfo.odd,  true);
    info.gsEnergy = info.even.baseE;
    return info;
}

// ---------------------------------------------------------------------------
// getStateInfoToCutoff
// ---------------------------------------------------------------------------
// Backtracking DFS: one shared `choices` vector mutated in-place (push/pop).
// The old stack-based approach copied choices (up to N/2 ints) at every node;
// for N=100 (50 blocks) that caused O(50 * nodes) heap allocations and made
// C++ slower than Python despite identical algorithmic complexity.
static void dfsStates(
    const std::vector<Eigen::VectorXd>&              exEs,
    int                                               idx,
    double                                            current,
    int                                               parity,
    int                                               parityTarget,
    double                                            cutoff,
    std::vector<int>&                                 choices,
    std::vector<std::pair<double, std::vector<int>>>& results)
{
    if (idx == static_cast<int>(exEs.size())) {
        if (parity == parityTarget)
            results.push_back({current, choices});
        return;
    }
    // exEs are sorted ascending (SelfAdjointEigenSolver guarantee).
    // Break as soon as the running sum exceeds the cutoff.
    for (int vi = 0; vi < 4; ++vi) {
        double newSum = current + exEs[idx](vi);
        if (newSum > cutoff) break;
        // valIdx 1 and 2 are single-particle excitations -> flip parity.
        choices.push_back(vi);
        dfsStates(exEs, idx + 1, newSum,
                  (vi == 1 || vi == 2) ? 1 - parity : parity,
                  parityTarget, cutoff, choices, results);
        choices.pop_back();
    }
}

std::vector<State>
TFIMModel::getStateInfoToCutoff(const EigenInfo& eigenInfo, double maxExEnergy) {
    double gsEnergy  = eigenInfo.gsEnergy;
    double maxEnergy = gsEnergy + maxExEnergy + 1e-12;

    std::vector<State> states;

    for (const std::string& sector : std::array<std::string, 2>{"even", "odd"}) {
        const SectorEigenInfo& si = (sector == "even") ? eigenInfo.even : eigenInfo.odd;

        std::vector<int>                                   choices;
        std::vector<std::pair<double, std::vector<int>>>   enInfo;
        choices.reserve(si.exEs.size());

        dfsStates(si.exEs, 0, si.baseE, 0, si.targetParity, maxEnergy, choices, enInfo);

        for (auto& [en, positions] : enInfo)
            states.push_back({en, sector, std::move(positions)});
    }

    std::sort(states.begin(), states.end(),
              [](const State& a, const State& b) { return a.en < b.en; });

    assert(std::abs(states[0].en - gsEnergy) < 1e-12);
    return states;
}

// ---------------------------------------------------------------------------
// vdotStates
// ---------------------------------------------------------------------------
// Product over blocks of <state1_block | state2_block>.
// Returns 0 for cross-sector pairs (they are orthogonal by symmetry).
// Eigen's VectorXcd::dot() conjugates the left argument, matching np.vdot().
std::complex<double>
TFIMModel::vdotStates(const State& state1, const EigenInfo& eigenInfo1,
                       const State& state2, const EigenInfo& eigenInfo2) {
    if (state1.sector != state2.sector) return {0.0, 0.0};

    const SectorEigenInfo& info1 =
        (state1.sector == "even") ? eigenInfo1.even : eigenInfo1.odd;
    const SectorEigenInfo& info2 =
        (state2.sector == "even") ? eigenInfo2.even : eigenInfo2.odd;

    std::complex<double> result{1.0, 0.0};
    int numBlocks = static_cast<int>(state1.positions.size());

    for (int i = 0; i < numBlocks; ++i) {
        Eigen::VectorXcd s1 = info1.evs[i].col(state1.positions[i]);
        Eigen::VectorXcd s2 = info2.evs[i].col(state2.positions[i]);
        result *= s1.dot(s2);  // dot() conjugates left arg: conj(s1) . s2
    }
    return result;
}

// ---------------------------------------------------------------------------
// evalMatOnStates / evalMatMatOnStates
// ---------------------------------------------------------------------------
// Core helpers receive pre-selected eigenvectors and matrices.
// Both use prefix/suffix products instead of dividing out individual overlaps,
// which is division-free and correct even if a block overlap is exactly zero.
//
// evalMatOnStates formula (M block-diagonal):
//   <ψL|M|ψR> = Σ_i  (∏_{j≠i} <sL_j|sR_j>) · <sL_i|M_i|sR_i>
//
// evalMatMatOnStates formula:
//   diagonal (same block):    Σ_i  (∏_{j≠i} <sL_j|sR_j>) · <sL_i|M1_i M2_i|sR_i>
//   off-diagonal (diff blocks): Σ_{i≠k} (∏_{j≠i,j≠k} <sL_j|sR_j>) · <sL_i|M1_i|sR_i> · <sL_k|M2_k|sR_k>
//   Off-diagonal coefficients use a range-product table (division-free, O(N²)).

static std::complex<double> evalMatCore(
    const std::vector<Eigen::MatrixXcd>& mats,
    const std::vector<Eigen::VectorXcd>& sL,
    const std::vector<Eigen::VectorXcd>& sR)
{
    int n = static_cast<int>(mats.size());

    std::vector<std::complex<double>> blockOv(n);
    for (int i = 0; i < n; ++i)
        blockOv[i] = sL[i].dot(sR[i]);

    std::vector<std::complex<double>> prefix(n + 1, 1.0), suffix(n + 1, 1.0);
    for (int i = 0;     i < n; ++i) prefix[i + 1] = prefix[i] * blockOv[i];
    for (int i = n - 1; i >= 0; --i) suffix[i]    = suffix[i + 1] * blockOv[i];

    std::complex<double> val = 0.0;
    for (int i = 0; i < n; ++i)
        val += prefix[i] * suffix[i + 1] * sL[i].dot(mats[i] * sR[i]);
    return val;
}

static std::complex<double> evalMatMatCore(
    const std::vector<Eigen::MatrixXcd>& mats1,
    const std::vector<Eigen::MatrixXcd>& mats2,
    const std::vector<Eigen::VectorXcd>& sL,
    const std::vector<Eigen::VectorXcd>& sR)
{
    int n = static_cast<int>(mats1.size());

    std::vector<std::complex<double>> blockOv(n), matOv1(n), matOv2(n), matMatOv(n);
    for (int i = 0; i < n; ++i) {
        blockOv[i]  = sL[i].dot(sR[i]);
        matOv1[i]   = sL[i].dot(mats1[i] * sR[i]);
        matOv2[i]   = sL[i].dot(mats2[i] * sR[i]);
        matMatOv[i] = sL[i].dot(mats1[i] * (mats2[i] * sR[i]));
    }

    std::vector<std::complex<double>> prefix(n + 1, 1.0), suffix(n + 1, 1.0);
    for (int i = 0;     i < n; ++i) prefix[i + 1] = prefix[i] * blockOv[i];
    for (int i = n - 1; i >= 0; --i) suffix[i]    = suffix[i + 1] * blockOv[i];

    // Range-product table: rp[a][b] = ∏_{m=a}^{b-1} blockOv[m], rp[a][a] = 1.
    // For i < k: coeff(i,k) = prefix[i] * rp[i+1][k] * suffix[k+1]
    // For i > k: coeff(i,k) = prefix[k] * rp[k+1][i] * suffix[i+1]
    std::vector<std::vector<std::complex<double>>> rp(n + 1,
        std::vector<std::complex<double>>(n + 1, 1.0));
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b <= n; ++b)
            rp[a][b] = rp[a][b - 1] * blockOv[b - 1];

    std::complex<double> val = 0.0;

    // Diagonal: M1 and M2 act on the same block.
    for (int i = 0; i < n; ++i)
        val += prefix[i] * suffix[i + 1] * matMatOv[i];

    // Off-diagonal: M1 on block i, M2 on block k ≠ i.
    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < n; ++k) {
            if (i == k) continue;
            std::complex<double> coeff = (i < k)
                ? prefix[i] * rp[i + 1][k] * suffix[k + 1]
                : prefix[k] * rp[k + 1][i] * suffix[i + 1];
            val += coeff * matOv1[i] * matOv2[k];
        }
    }
    return val;
}

// Build the per-block left/right eigenvector lists for a given state/eigenInfo pair.
static std::vector<Eigen::VectorXcd> stateVecs(const State& state, const EigenInfo& info) {
    const SectorEigenInfo& si = (state.sector == "even") ? info.even : info.odd;
    int n = static_cast<int>(state.positions.size());
    std::vector<Eigen::VectorXcd> vecs(n);
    for (int i = 0; i < n; ++i)
        vecs[i] = si.evs[i].col(state.positions[i]);
    return vecs;
}

std::complex<double> TFIMModel::evalMatOnStates(
    const MatInfo& matInfo, const State& state, const EigenInfo& eigenInfo)
{
    const std::string& sector = state.sector;
    const std::vector<Eigen::MatrixXcd>& mats = (sector == "even") ? matInfo.even : matInfo.odd;
    auto vecs = stateVecs(state, eigenInfo);
    return evalMatCore(mats, vecs, vecs);
}

std::complex<double> TFIMModel::evalMatOnStates(
    const MatInfo& matInfo,
    const State& stateL, const EigenInfo& eigenInfoL,
    const State& stateR, const EigenInfo& eigenInfoR)
{
    if (stateL.sector != stateR.sector) return {0.0, 0.0};
    const std::string& sector = stateL.sector;
    const std::vector<Eigen::MatrixXcd>& mats = (sector == "even") ? matInfo.even : matInfo.odd;
    return evalMatCore(mats, stateVecs(stateL, eigenInfoL), stateVecs(stateR, eigenInfoR));
}

std::complex<double> TFIMModel::evalMatMatOnStates(
    const MatInfo& matInfo1, const MatInfo& matInfo2,
    const State& state, const EigenInfo& eigenInfo)
{
    const std::string& sector = state.sector;
    const std::vector<Eigen::MatrixXcd>& m1 = (sector == "even") ? matInfo1.even : matInfo1.odd;
    const std::vector<Eigen::MatrixXcd>& m2 = (sector == "even") ? matInfo2.even : matInfo2.odd;
    auto vecs = stateVecs(state, eigenInfo);
    return evalMatMatCore(m1, m2, vecs, vecs);
}

std::complex<double> TFIMModel::evalMatMatOnStates(
    const MatInfo& matInfo1, const MatInfo& matInfo2,
    const State& stateL, const EigenInfo& eigenInfoL,
    const State& stateR, const EigenInfo& eigenInfoR)
{
    if (stateL.sector != stateR.sector) return {0.0, 0.0};
    const std::string& sector = stateL.sector;
    const std::vector<Eigen::MatrixXcd>& m1 = (sector == "even") ? matInfo1.even : matInfo1.odd;
    const std::vector<Eigen::MatrixXcd>& m2 = (sector == "even") ? matInfo2.even : matInfo2.odd;
    return evalMatMatCore(m1, m2, stateVecs(stateL, eigenInfoL), stateVecs(stateR, eigenInfoR));
}

// ---------------------------------------------------------------------------
// calcTotalZ
// ---------------------------------------------------------------------------
// Partition function summed over both parity sectors.
// For each block, weights[j] = exp(-exEs[j] / T). The per-sector contribution
// uses the parity projection: Z_sector = prod_k(w0+w1+w2+w3) ± prod_k(w0-w1-w2+w3),
// with sign determined by targetParity.
double TFIMModel::calcTotalZ(const EigenInfo& eigenInfo, double T) {
    if (T == 0.0) return 1.0;
    double Z         = 0.0;
    double gsEnergy  = eigenInfo.gsEnergy;

    for (const std::string& sector : std::array<std::string, 2>{"even", "odd"}) {
        const SectorEigenInfo& si = (sector == "even") ? eigenInfo.even : eigenInfo.odd;
        int    paritySign  = (si.targetParity == 0) ? 1 : -1;
        double energyShift = si.baseE - gsEnergy;

        double Zplus = 1.0, Zminus = 1.0;
        for (const auto& exEs : si.exEs) {
            double w0 = std::exp(-exEs(0) / T);
            double w1 = std::exp(-exEs(1) / T);
            double w2 = std::exp(-exEs(2) / T);
            double w3 = std::exp(-exEs(3) / T);
            Zplus  *= (w0 + w1 + w2 + w3);
            Zminus *= (w0 - w1 - w2 + w3);
        }
        Z += 0.5 * (Zplus + paritySign * Zminus) * std::exp(-energyShift / T);
    }
    return Z;
}

// ---------------------------------------------------------------------------
// calcStatesZ
// ---------------------------------------------------------------------------
// Boltzmann sum over a discrete set of states, normalised to the lowest-energy
// state (states[0].en, which equals gsEnergy after getStateInfoToCutoff).
bool TFIMModel::printInfo = false;

double TFIMModel::calcStatesZ(const std::vector<State>& states, double T) {
    if (T == 0.0) return 1.0;
    double E0 = states[0].en;
    double Z = 0.0;
    for (const auto& s : states)
        Z += std::exp(-(s.en - E0) / T);
    return Z;
}

// ---------------------------------------------------------------------------
// getStateInfoToZTol
// ---------------------------------------------------------------------------
// Returns the minimum set of lowest-energy states whose Boltzmann sum covers
// at least (1 - zTol) of the exact partition function calcTotalZ.
//
// Strategy: start with an energy cutoff that is intentionally too small
// (undershoots), then widen by x10 in Boltzmann weight per iteration until
// we have enough states. The final DFS call overshoots the true cutoff by at
// most x10 in Boltzmann weight. For large systems where the density of states
// grows rapidly with energy, this is critical: a formula that overshoots even
// moderately can trigger an exponentially larger (and much slower) DFS.
// Once we have a sufficient pool, we trim to the exact minimum prefix needed.
std::vector<State> TFIMModel::getStateInfoToZTol(const EigenInfo& eigenInfo,
                                                  double T, double zTol,
                                                  double multiplier) {
    double ZTotal          = calcTotalZ(eigenInfo, T);
    double target          = (1.0 - zTol) * ZTotal;
    double boltzmannCutoff = zTol * ZTotal;  // start above the answer, shrink below it

    while (true) {
        boltzmannCutoff /= multiplier;
        double maxExEnergy = -std::log(boltzmannCutoff) * T;
        auto   states      = getStateInfoToCutoff(eigenInfo, maxExEnergy);
        double ZActual     = calcStatesZ(states, T);

        if (printInfo)
            python_print(format_string("So far: ", states.size(),
                                       " -> ", ZActual / ZTotal));

        if (ZActual >= target) {
            if (T == 0.0) { states.resize(1); return states; }
            // Trim to the minimum prefix whose cumulative Z reaches target.
            double E0 = states[0].en, cumZ = 0.0;
            for (std::size_t k = 0; k < states.size(); ++k) {
                cumZ += std::exp(-(states[k].en - E0) / T);
                if (cumZ >= target) {
                    states.resize(k + 1);
                    return states;
                }
            }
            return states;
        }
    }
}

// ---------------------------------------------------------------------------
// getOverlapPart (internal helper)
// ---------------------------------------------------------------------------
// For one block eigenvector `ev`, compute overlaps against all four eigenstates
// of the next EigenInfo at the same block. Non-negligible overlaps become
// OverlapNodes; each node then recurses into the remaining EigenInfos.
// Returns an empty vector at the leaf level (remainingEigenInfos is empty).
static OverlapTree getOverlapPart(
    const std::string&          sector,
    int                          mom_iter,
    const Eigen::VectorXcd&      ev,
    const std::vector<EigenInfo>& remainingEigenInfos)
{
    if (remainingEigenInfos.empty()) return {};

    const SectorEigenInfo& nextSi = (sector == "even")
        ? remainingEigenInfos[0].even
        : remainingEigenInfos[0].odd;

    const Eigen::MatrixXcd& nextEvs = nextSi.evs[mom_iter];
    // overlaps(j) = <nextEvs[:,j] | ev> = conj(nextEvs[:,j]) . ev
    Eigen::VectorXcd overlaps = nextEvs.adjoint() * ev;

    std::vector<EigenInfo> remaining1(remainingEigenInfos.begin() + 1,
                                      remainingEigenInfos.end());
    OverlapTree result;
    for (int pos = 0; pos < 4; ++pos) {
        if (std::abs(overlaps(pos)) > 1e-12) {
            OverlapNode node;
            node.exE      = nextSi.exEs[mom_iter](pos);
            node.overlap  = overlaps(pos);
            node.pos      = pos;
            node.children = getOverlapPart(sector, mom_iter, nextEvs.col(pos), remaining1);
            result.push_back(std::move(node));
        }
    }
    return result;
}

// ---------------------------------------------------------------------------
// getOverlaps (internal helper)
// ---------------------------------------------------------------------------
// For every block and every eigenstate in baseEigenInfo, compute the full
// overlap tree into the sequence remainingEigenInfos.
static AllOverlaps getOverlaps(
    const EigenInfo&              baseEigenInfo,
    const std::vector<EigenInfo>& remainingEigenInfos)
{
    AllOverlaps result;
    for (int si = 0; si < 2; ++si) {
        const std::string sector = (si == 0) ? "even" : "odd";
        const SectorEigenInfo& sec = (si == 0) ? baseEigenInfo.even : baseEigenInfo.odd;
        SectorOverlaps& out       = (si == 0) ? result.even : result.odd;

        int numBlocks = static_cast<int>(sec.evs.size());
        out.resize(numBlocks);
        for (int mom_iter = 0; mom_iter < numBlocks; ++mom_iter) {
            out[mom_iter].resize(4);
            for (int iter = 0; iter < 4; ++iter)
                out[mom_iter][iter] = getOverlapPart(
                    sector, mom_iter, sec.evs[mom_iter].col(iter), remainingEigenInfos);
        }
    }
    return result;
}

// ---------------------------------------------------------------------------
// calcApproxGParts (internal helper)
// ---------------------------------------------------------------------------
// DFS over inter-Hamiltonian overlap paths, computing Green's function parts.
// possiblePaths[block_idx] is the overlap tree for the base-state eigenstate
// at that block. remainingExs[0] is the base energy offset (E10 or E20);
// the DFS adds per-block excitation energies on top of it.
//
// Returns (GParts, GCounts):
//   GParts[0][key]  = GVal  for G1  (one entry per complete G1 path)
//   GParts[1][key] += GVal_G1 * GVal_G2  accumulated across G1 paths
//   GCounts[i]      = number of unique path keys at level i
using GPartsMap = std::unordered_map<std::string, std::complex<double>>;

// Forward declaration so dfsGParts can call calcApproxGPartsImpl recursively.
static std::pair<std::vector<GPartsMap>, std::vector<int>>
calcApproxGPartsImpl(const std::vector<OverlapTree>& possiblePaths,
                     const std::vector<double>&       remainingExs,
                     double wi0, double gamma, double pruningTol);

static void dfsGParts(
    const std::vector<OverlapTree>& possiblePaths,
    const std::vector<double>&       remainingExs,
    double wi0, double gamma, double pruningTol,
    int idx, double currentEx, std::complex<double> currentOv,
    std::string& currentKey, std::vector<int>& currentIdxs,
    std::vector<GPartsMap>& GParts, std::vector<int>& GCounts)
{
    int n = static_cast<int>(possiblePaths.size());
    if (idx == n) {
        std::complex<double> GVal = currentOv / std::complex<double>(wi0 - currentEx, gamma);
        GParts[0][currentKey] = GVal;

        if (remainingExs.size() > 1) {
            // Build next-level possible paths from the children of each chosen node.
            std::vector<OverlapTree> nextPossiblePaths(n);
            for (int i = 0; i < n; ++i)
                nextPossiblePaths[i] = possiblePaths[i][currentIdxs[i]].children;

            auto [nextGParts, nextCounts] = calcApproxGPartsImpl(
                nextPossiblePaths,
                std::vector<double>(remainingExs.begin() + 1, remainingExs.end()),
                wi0, gamma, pruningTol);

            for (int ni = 0; ni < static_cast<int>(nextGParts.size()); ++ni) {
                for (auto& [partKey, partVal] : nextGParts[ni])
                    GParts[ni + 1][partKey] += GVal * partVal;
                GCounts[ni + 1] += nextCounts[ni];
            }
        }
        return;
    }

    for (int path_idx = 0; path_idx < static_cast<int>(possiblePaths[idx].size()); ++path_idx) {
        const OverlapNode& node = possiblePaths[idx][path_idx];
        double newEx                  = currentEx + node.exE;
        std::complex<double> newOv    = currentOv * node.overlap;

        // Conservative pruning: use |gamma| as denominator when newEx <= wi0
        // (largest possible |G| for frequencies below wi0).
        double absDenom2 = (newEx > wi0)
            ? (wi0 - newEx) * (wi0 - newEx) + gamma * gamma
            : gamma * gamma;
        if (std::norm(newOv) / absDenom2 > pruningTol) {
            currentKey += static_cast<char>('0' + node.pos);
            currentIdxs.push_back(path_idx);
            dfsGParts(possiblePaths, remainingExs, wi0, gamma, pruningTol,
                      idx + 1, newEx, newOv, currentKey, currentIdxs, GParts, GCounts);
            currentIdxs.pop_back();
            currentKey.pop_back();
        }
    }
}

static std::pair<std::vector<GPartsMap>, std::vector<int>>
calcApproxGPartsImpl(const std::vector<OverlapTree>& possiblePaths,
                     const std::vector<double>&       remainingExs,
                     double wi0, double gamma, double pruningTol)
{
    int n = static_cast<int>(possiblePaths.size());
    std::vector<GPartsMap> GParts(remainingExs.size());
    std::vector<int>       GCounts(remainingExs.size(), 0);

    std::string      currentKey;
    std::vector<int> currentIdxs;
    currentKey.reserve(n);
    currentIdxs.reserve(n);

    dfsGParts(possiblePaths, remainingExs, wi0, gamma, pruningTol,
              0, remainingExs[0], {1.0, 0.0}, currentKey, currentIdxs, GParts, GCounts);

    GCounts[0] += static_cast<int>(GParts[0].size());
    return {std::move(GParts), std::move(GCounts)};
}

// ---------------------------------------------------------------------------
// preCalcGInfo
// ---------------------------------------------------------------------------
std::pair<AllEs, AllOverlaps>
TFIMModel::preCalcGInfo(int N, double J, double h, double D) {
    EigenInfo eigenInfo0 = getEigenInfo(N, J,               h);
    EigenInfo eigenInfo1 = getEigenInfo(N, J + D,           h);
    EigenInfo eigenInfo2 = getEigenInfo(N, (J + 2.0*D)/2.0, h/2.0);

    // Ground state (maxExEnergy = 0 gives exactly one state: the GS)
    std::vector<State> states0 = getStateInfoToCutoff(eigenInfo0, 0.0);
    const State& state0        = states0[0];

    // D perturbation matrices: getMats(N, D, h=0) gives H_D with J=D, h=0
    std::vector<Eigen::MatrixXcd> dMats = getMats(N, D, 0.0, state0.sector);

    // DExp = sum_block <GS_block | D_block | GS_block>
    const SectorEigenInfo& si0 = (state0.sector == "even") ? eigenInfo0.even : eigenInfo0.odd;
    double DExp = 0.0;
    for (int i = 0; i < static_cast<int>(state0.positions.size()); ++i) {
        Eigen::VectorXcd sv = si0.evs[i].col(state0.positions[i]);
        // sv.dot(M*sv) = conj(sv).(M*sv) = <sv|M|sv>
        DExp += (sv.dot(dMats[i] * sv)).real();
    }

    AllEs allEs;
    allEs.DExp    = DExp;
    allEs.even.E1 = eigenInfo1.even.baseE;
    allEs.even.E2 = eigenInfo2.even.baseE;
    allEs.odd.E1  = eigenInfo1.odd.baseE;
    allEs.odd.E2  = eigenInfo2.odd.baseE;

    AllOverlaps allOverlaps = getOverlaps(eigenInfo0, {eigenInfo1, eigenInfo2});
    return {std::move(allEs), std::move(allOverlaps)};
}

// ---------------------------------------------------------------------------
// calcJWG1G2
// ---------------------------------------------------------------------------
std::pair<double, double>
TFIMModel::calcJWG1G2(const State& baseState,
                       const AllEs& allEs, const AllOverlaps& allOverlaps,
                       double wi0, double gamma, double pruningTol, bool pInfo)
{
    const std::string& sector = baseState.sector;
    const SectorEs& sEs = (sector == "even") ? allEs.even : allEs.odd;

    double E10 = sEs.E1 - baseState.en       - allEs.DExp;
    double E20 = sEs.E2 - baseState.en / 2.0 - allEs.DExp;

    // possiblePaths[block] = overlap tree for the chosen eigenstate at that block
    const SectorOverlaps& sOv = (sector == "even") ? allOverlaps.even : allOverlaps.odd;
    int numBlocks = static_cast<int>(baseState.positions.size());
    std::vector<OverlapTree> possiblePaths(numBlocks);
    for (int i = 0; i < numBlocks; ++i)
        possiblePaths[i] = sOv[i][baseState.positions[i]];

    auto [GParts, GCounts] = calcApproxGPartsImpl(possiblePaths, {E10, E20},
                                                   wi0, gamma, pruningTol);

    if (pInfo) {
        for (int i = 0; i < static_cast<int>(GCounts.size()); ++i)
            python_print("States used for G", i + 1, ": ", GCounts[i]);
    }

    double G1 = 0.0, G2 = 0.0;
    for (auto& [k, v] : GParts[0]) G1 += std::norm(v);
    for (auto& [k, v] : GParts[1]) G2 += std::norm(v);
    return {G1, G2};
}

// calcJWG1
// ---------------------------------------------------------------------------
double
TFIMModel::calcJWG1(const State& baseState,
                    const AllEs& allEs, const AllOverlaps& allOverlaps,
                    double wi0, double gamma, double pruningTol, bool pInfo)
{
    const std::string& sector = baseState.sector;
    const SectorEs& sEs = (sector == "even") ? allEs.even : allEs.odd;

    double E10 = sEs.E1 - baseState.en - allEs.DExp;

    const SectorOverlaps& sOv = (sector == "even") ? allOverlaps.even : allOverlaps.odd;
    int numBlocks = static_cast<int>(baseState.positions.size());
    std::vector<OverlapTree> possiblePaths(numBlocks);
    for (int i = 0; i < numBlocks; ++i)
        possiblePaths[i] = sOv[i][baseState.positions[i]];

    auto [GParts, GCounts] = calcApproxGPartsImpl(possiblePaths, {E10},
                                                   wi0, gamma, pruningTol);

    if (pInfo)
        python_print("States used for G1: ", GCounts[0]);

    double G1 = 0.0;
    for (auto& [k, v] : GParts[0]) G1 += std::norm(v);
    return G1;
}
