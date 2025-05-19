#pragma once

#include <utility>
#include <vector>
#include <stack>

#include "graph.h"
#include "adjList.h"

struct pair_hash {
    std::size_t operator()(const std::pair<int, int>& p) const {
        return std::hash<int>()(p.first) ^ (std::hash<int>()(p.second) << 1);
    }
};

namespace akt {
	// Returns the shortest betweenness and shortest foremost betweenness (with strictness depending on the parameter)
	std::pair<std::vector<double>, std::vector<double>> shortestBetweenness(const akt::Graph& g, bool strict);

	// Returns the shortest betweenness approximated and shortest foremost betweenness (with strictness depending on the parameter) with adj
	std::pair<std::vector<double>, std::vector<double>> shortestBetweennessApproxAdj(const akt::GraphAdj& g, bool strict, int samples, int seed, double eta, std::unordered_map<std::pair<int, int>, double, pair_hash> probs = {}, bool nonUniform = false);

	std::pair<std::vector<double>, std::vector<double>> shortestBetweennessApproxAdjDelta(const akt::GraphAdj& g, bool strict, int samples, int seed, int delta, double eta);

	void computeScoresProbs(const GraphAdj& g, std::unordered_map<std::pair<int, int>, double, pair_hash>& scores, std::unordered_map<std::pair<int, int>, double, pair_hash>& probs);

	
} // end namespace akt
