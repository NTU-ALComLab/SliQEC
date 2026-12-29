#include <utility>
#include <vector>

#include "gateType.h"

// SWAP elimination for full equivalence checking (--p 0).
//
// A SWAP on one side of the miter separates the row and column variables of its qubits, which
// are adjacent in the variable order, and the intermediate BDDs can grow exponentially.
// Instead, each SWAP is removed and the later gates are relabelled. This writes a circuit as
// C = P E, with E SWAP-free and P a qubit permutation. C1 = e^{i phi} C2 iff
// E1 = e^{i phi} P1^{-1} P2 E2, so the check runs on E1 against E2 followed by the relative
// permutation P1^{-1} P2, appended as at most n - 1 SWAPs (none if both end in the same order).

// Remove the SWAPs of one circuit. Returns where: the state that the SWAP-free circuit leaves
// on qubit w is left by the original circuit on qubit where[w].
static std::vector<int> dropSwaps(std::vector<GateType> &gates, std::vector<std::vector<int>> &qubits, int n)
{
    std::vector<int> where(n), held(n);     // held[p]: qubit of the SWAP-free circuit held by p
    for (int w = 0; w < n; ++w) where[w] = held[w] = w;

    std::vector<GateType> outGates;
    std::vector<std::vector<int>> outQubits;
    for (size_t g = 0; g < gates.size(); ++g)
    {
        if (gates[g] == GateType::SWAP)
        {
            int a = qubits[g][0], b = qubits[g][1];
            std::swap(held[a], held[b]);
            where[held[a]] = a;
            where[held[b]] = b;
            continue;
        }
        std::vector<int> q = qubits[g];
        for (int &p : q) p = held[p];
        outGates.push_back(gates[g]);
        outQubits.push_back(q);
    }
    gates.swap(outGates);
    qubits.swap(outQubits);
    return where;
}

// Append SWAPs that move the state of qubit w to qubit target[w].
static void appendPermutation(std::vector<GateType> &gates, std::vector<std::vector<int>> &qubits, const std::vector<int> &target)
{
    int n = target.size();
    std::vector<int> at(n), on(n);          // at[w]: qubit holding the state of w; on[p]: state held by p
    for (int w = 0; w < n; ++w) at[w] = on[w] = w;
    for (int w = 0; w < n; ++w)
    {
        int t = target[w];
        if (at[w] == t) continue;
        int aw = at[w], other = on[t];
        gates.push_back(GateType::SWAP);
        qubits.push_back({aw, t});
        on[aw] = other;
        on[t] = w;
        at[other] = aw;
        at[w] = t;
    }
}

void elideSwaps(std::vector<std::vector<GateType>> &gates, std::vector<std::vector<std::vector<int>>> &qubits, int n)
{
    std::vector<int> where0 = dropSwaps(gates[0], qubits[0], n);
    std::vector<int> where1 = dropSwaps(gates[1], qubits[1], n);
    std::vector<int> inv0(n), target(n);
    for (int w = 0; w < n; ++w) inv0[where0[w]] = w;
    for (int w = 0; w < n; ++w) target[w] = inv0[where1[w]];
    appendPermutation(gates[1], qubits[1], target);
}
