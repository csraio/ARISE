// predict::min_cost_assignment: checked against trying every pairing on small random
// matrices (a fixed-seed generator, so every run and platform sees the same matrices).

#include "arise/predict/assignment.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

namespace {

using arise::predict::min_cost_assignment;

double total(const std::vector<double>& cost, std::size_t columns,
             const std::vector<std::size_t>& pairing) {
    double sum = 0;
    for (std::size_t row = 0; row < pairing.size(); ++row) {
        sum += cost[(row * columns) + pairing[row]];
    }
    return sum;
}

// The smallest total over every way to give each row a distinct column.
double brute_force(const std::vector<double>& cost, std::size_t rows, std::size_t columns) {
    std::vector<std::size_t> order(columns);
    std::iota(order.begin(), order.end(), 0);
    double best = std::numeric_limits<double>::infinity();
    bool more = true;
    while (more) {
        double sum = 0;
        for (std::size_t row = 0; row < rows; ++row) {
            sum += cost[(row * columns) + order[row]];
        }
        best = std::min(best, sum);
        more = std::next_permutation(order.begin(), order.end());
    }
    return best;
}

// One random matrix from `draws`: the pairing uses distinct columns and reaches the
// smallest total.
void check_random_matrix(std::mt19937& draws, int trial) {
    const std::size_t rows = 1 + (draws() % 6U);
    const std::size_t columns = rows + (draws() % 3U);
    std::vector<double> cost(rows * columns);
    for (auto& c : cost) {
        c = static_cast<double>(draws() % 1000U) / 10.0;  // ties happen too
    }
    const auto pairing = min_cost_assignment(cost, rows, columns);
    ASSERT_EQ(pairing.size(), rows) << trial;
    std::vector<std::size_t> used = pairing;
    std::sort(used.begin(), used.end());
    EXPECT_EQ(std::adjacent_find(used.begin(), used.end()), used.end()) << trial;
    EXPECT_LT(used.back(), columns) << trial;
    EXPECT_DOUBLE_EQ(total(cost, columns, pairing), brute_force(cost, rows, columns)) << trial;
}

TEST(MinCostAssignment, MatchesTryingEveryPairingOnRandomMatrices) {
    // A fixed seed on purpose: every run and platform checks the same matrices.
    std::mt19937 draws{20261206U};  // NOLINT(bugprone-random-generator-seed)
    for (int trial = 0; trial < 300; ++trial) {
        check_random_matrix(draws, trial);
    }
}

TEST(MinCostAssignment, PrefersTheCheaperCrossedPairing) {
    // Row 0 alone would take column 0, but the total is smaller when row 1 gets it.
    const std::vector<double> cost = {
        1,
        2,  //
        1,
        10,  //
    };
    EXPECT_EQ(min_cost_assignment(cost, 2, 2), (std::vector<std::size_t>{1, 0}));
}

TEST(MinCostAssignment, RejectsImpossibleShapes) {
    const std::vector<double> cost = {1, 2, 3, 4, 5, 6};
    EXPECT_TRUE(min_cost_assignment(cost, 0, 6).empty());
    EXPECT_TRUE(min_cost_assignment(cost, 3, 2).empty());  // more rows than columns
    EXPECT_TRUE(min_cost_assignment(cost, 2, 2).empty());  // wrong size
    EXPECT_EQ(min_cost_assignment(cost, 2, 3).size(), 2U);
}

}  // namespace
