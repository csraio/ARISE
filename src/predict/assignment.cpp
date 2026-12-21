#include "arise/predict/assignment.hpp"

#include <limits>

namespace arise::predict {
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();

// Kuhn-Munkres with potentials in the shortest-augmenting-path form: rows are added one at
// a time, each by growing a tree of tight columns until a free column is reached. Indices
// are 1-based; column 0 is a sentinel holding the row being added.
class Solver {
public:
    Solver(std::span<const double> cost, std::size_t rows, std::size_t columns)
        : cost_(cost),
          columns_(columns),
          u_(rows + 1, 0.0),
          v_(columns + 1, 0.0),
          row_of_(columns + 1, 0),
          way_(columns + 1, 0),
          least_(columns + 1),
          used_(columns + 1) {}

    void add_row(std::size_t row) {
        row_of_[0] = row;
        least_.assign(columns_ + 1, kInfinity);
        used_.assign(columns_ + 1, 0);
        std::size_t column = 0;
        while (true) {
            used_[column] = 1;
            column = grow(column);
            if (row_of_[column] == 0) {
                break;  // a free column: the tree reaches it
            }
        }
        augment(column);
    }

    [[nodiscard]] std::vector<std::size_t> pairing(std::size_t rows) const {
        std::vector<std::size_t> result(rows);
        for (std::size_t j = 1; j <= columns_; ++j) {
            if (row_of_[j] != 0) {
                result[row_of_[j] - 1] = j - 1;
            }
        }
        return result;
    }

private:
    // Relaxes every unused column from the row matched to `column`, moves the potentials by
    // the smallest slack, and returns the column that slack makes tight.
    std::size_t grow(std::size_t column) {
        const std::size_t current = row_of_[column];
        // The reduced cost of (current, j) is costs[j - 1] - u - v_[j]; the row's place and
        // potential are looked up once.
        const auto costs = cost_.subspan((current - 1) * columns_, columns_);
        const double u = u_[current];
        double delta = kInfinity;
        std::size_t next = 0;
        for (std::size_t j = 1; j <= columns_; ++j) {
            if (used_[j] != 0) {
                continue;
            }
            const double slack = costs[j - 1] - u - v_[j];
            if (slack < least_[j]) {
                least_[j] = slack;
                way_[j] = column;
            }
            if (least_[j] < delta) {
                delta = least_[j];
                next = j;
            }
        }
        for (std::size_t j = 0; j <= columns_; ++j) {
            if (used_[j] != 0) {
                u_[row_of_[j]] += delta;
                v_[j] -= delta;
            } else {
                least_[j] -= delta;
            }
        }
        return next;
    }

    // Flips the matching along the tree path from the free `column` back to the sentinel.
    void augment(std::size_t column) {
        while (column != 0) {
            const std::size_t previous = way_[column];
            row_of_[column] = row_of_[previous];
            column = previous;
        }
    }

    std::span<const double> cost_;
    std::size_t columns_;
    std::vector<double> u_;
    std::vector<double> v_;
    std::vector<std::size_t> row_of_;  // row matched to each column (0: none)
    std::vector<std::size_t> way_;
    std::vector<double> least_;
    std::vector<unsigned char>
        used_;  // whether each column is in the tree (bytes, not bits: faster)
};

}  // namespace

std::vector<std::size_t> min_cost_assignment(std::span<const double> cost, std::size_t rows,
                                             std::size_t columns) {
    if (rows == 0 || rows > columns || cost.size() != rows * columns) {
        return {};
    }
    Solver solver{cost, rows, columns};
    for (std::size_t row = 1; row <= rows; ++row) {
        solver.add_row(row);
    }
    return solver.pairing(rows);
}

}  // namespace arise::predict
