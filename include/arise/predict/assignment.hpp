#pragma once
// Optimal one-to-one pairing (the assignment problem), used to pair observed peaks with a
// candidate's predicted carbons (the engine-2 plan, P2).

#include <cstddef>
#include <span>
#include <vector>

namespace arise::predict {

/// The pairing of each of `rows` rows with a distinct column (of `columns` >= rows) that
/// makes the total cost smallest; `cost` is row-major, rows x columns, every value finite.
/// Returns the column of each row; empty when rows is 0, rows > columns, or the cost
/// matrix has the wrong size. Ties are broken the same way on every platform. The
/// Hungarian algorithm with potentials, O(rows^2 x columns).
[[nodiscard]] std::vector<std::size_t> min_cost_assignment(std::span<const double> cost,
                                                           std::size_t rows, std::size_t columns);

}  // namespace arise::predict
