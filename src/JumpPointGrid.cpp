#include "JumpPointGrid.h"

#include <limits>
#include <stdexcept>

#ifdef _MSC_VER
#include <intrin.h>
#endif

namespace msjps {

namespace {

constexpr int MARGIN = 64;  // blocked cells before and after every line

int trailingZeros(std::uint64_t word) {
#ifdef _MSC_VER
    unsigned long index;
    _BitScanForward64(&index, word);
    return static_cast<int>(index);
#else
    return __builtin_ctzll(word);
#endif
}

int leadingZeros(std::uint64_t word) {
#ifdef _MSC_VER
    unsigned long index;
    _BitScanReverse64(&index, word);
    return 63 - static_cast<int>(index);
#else
    return __builtin_clzll(word);
#endif
}

}  // namespace

// ---------------------------------------------------------------------------------------------------------------------
// Bit maps
// ---------------------------------------------------------------------------------------------------------------------

JumpPointGrid::BitMap::BitMap(int length, int lines)
    : length(length),
      wordsPerLine((static_cast<std::size_t>(length) + 2 * MARGIN) / 64 + 2),
      words(wordsPerLine * (static_cast<std::size_t>(lines) + 2), 0) {}

void JumpPointGrid::BitMap::setTraversable(int position, int line) {
    const std::size_t bit = static_cast<std::size_t>(position + MARGIN);
    words[(line + 1) * wordsPerLine + bit / 64] |= std::uint64_t{1} << (bit % 64);
}

bool JumpPointGrid::BitMap::isTraversable(int position, int line) const {
    const std::size_t bit = static_cast<std::size_t>(position + MARGIN);
    return (words[(line + 1) * wordsPerLine + bit / 64] >> (bit % 64)) & 1;
}

std::uint64_t JumpPointGrid::BitMap::read(int position, int line) const {
    const std::size_t bit = static_cast<std::size_t>(position + MARGIN);
    const std::uint64_t* word = words.data() + (line + 1) * wordsPerLine + bit / 64;
    const int shift = static_cast<int>(bit % 64);
    return shift == 0 ? word[0] : (word[0] >> shift) | (word[1] << (64 - shift));
}

// ---------------------------------------------------------------------------------------------------------------------
// Construction
// ---------------------------------------------------------------------------------------------------------------------

JumpPointGrid::JumpPointGrid(const Grid& grid)
    : rows_(grid.empty() ? 0 : static_cast<int>(grid.front().size()), static_cast<int>(grid.size())),
      columns_(static_cast<int>(grid.size()), grid.empty() ? 0 : static_cast<int>(grid.front().size())) {
    const int width = this->width(), height = this->height();
    for (const auto& row : grid) {
        if (static_cast<int>(row.size()) != width) throw std::invalid_argument("JumpPointGrid: rows differ in width");
    }
    for (int y = 0; y < height; ++y) {
        for (int x = 0; x < width; ++x) {
            if (grid[y][x] != 0) continue;
            rows_.setTraversable(x, y);
            columns_.setTraversable(y, x);
        }
    }

    // Connected components. A legal diagonal move can be replaced by two cardinal ones, so these suffice.
    component_.assign(static_cast<std::size_t>(width) * height, -1);
    std::vector<Vertex> stack;
    int components = 0;
    const auto visit = [&](int x, int y) {
        if (!isFree(x, y)) return;
        int& component = component_[static_cast<std::size_t>(y) * width + x];
        if (component >= 0) return;
        component = components;
        stack.emplace_back(x, y);
    };
    for (int y = 0; y < height; ++y) {
        for (int x = 0; x < width; ++x) {
            visit(x, y);
            if (stack.empty()) continue;
            while (!stack.empty()) {
                const Vertex v = stack.back();
                stack.pop_back();
                visit(v.x - 1, v.y);
                visit(v.x + 1, v.y);
                visit(v.x, v.y - 1);
                visit(v.x, v.y + 1);
            }
            ++components;
        }
    }
}

bool JumpPointGrid::isTraversable(const Vertex& v) const {
    return v.x >= 0 && v.x < width() && v.y >= 0 && v.y < height() && isFree(v.x, v.y);
}

bool JumpPointGrid::areConnected(const Vertex& a, const Vertex& b) const {
    return isTraversable(a) && isTraversable(b) &&
           component_[static_cast<std::size_t>(a.y) * width() + a.x] ==
               component_[static_cast<std::size_t>(b.y) * width() + b.x];
}

// ---------------------------------------------------------------------------------------------------------------------
// Successors
// ---------------------------------------------------------------------------------------------------------------------

JumpPointGrid::Directions JumpPointGrid::successorDirections(const Vertex& v, const Vertex& d) const {
    Directions result;
    if (d == Vertex(0, 0)) {
        for (const Vertex& direction : {Vertex(1, 0), Vertex(0, 1), Vertex(-1, 0), Vertex(0, -1), Vertex(1, 1),
                                        Vertex(1, -1), Vertex(-1, 1), Vertex(-1, -1)}) {
            result.add(direction.x, direction.y);
        }
        return result;
    }
    // natural directions
    result.add(d.x, d.y);
    if (isDiagonal(d)) {
        result.add(d.x, 0);
        result.add(0, d.y);
        return result;  // no forced neighbors
    }
    // Forced directions: a side neighbor and the forward diagonal next to it, if the side neighbor is traversable and
    // the cell behind it is blocked.
    for (int side : {-1, 1}) {
        if (d.x != 0) {
            if (isFree(v.x, v.y + side) && !isFree(v.x - d.x, v.y + side)) {
                result.add(0, side);
                result.add(d.x, side);
            }
        } else if (isFree(v.x + side, v.y) && !isFree(v.x + side, v.y - d.y)) {
            result.add(side, 0);
            result.add(side, d.y);
        }
    }
    return result;
}

std::optional<Vertex> JumpPointGrid::jump(const Vertex& v, const Vertex& d, const Vertex& g) const {
    if (!isDiagonal(d)) {
        const int steps = scan(v, d, g);
        if (steps == 0) return std::nullopt;
        return v + steps * d;
    }
    for (Vertex u = v; isFree(u.x + d.x, u.y) && isFree(u.x, u.y + d.y) && isFree(u.x + d.x, u.y + d.y);) {
        u = u + d;
        if (u == g || scan(u, Vertex(d.x, 0), g) != 0 || scan(u, Vertex(0, d.y), g) != 0) return u;
    }
    return std::nullopt;
}

// Number of moves of a straight jump, 0 if it fails.
int JumpPointGrid::scan(const Vertex& v, const Vertex& d, const Vertex& g) const {
    const int none = std::numeric_limits<int>::max();
    if (d.x != 0) {
        const int distance = (g.x - v.x) * d.x;
        return scan(rows_, v.x, v.y, d.x, g.y == v.y && distance > 0 ? distance : none);
    }
    const int distance = (g.y - v.y) * d.y;
    return scan(columns_, v.y, v.x, d.y, g.x == v.x && distance > 0 ? distance : none);
}

// The same along a line of a bit map. A cell has a forced neighbor if a cell beside it is traversable and the cell
// before that one is blocked. Consecutive windows of 64 cells overlap in one cell, since this test needs two.
int JumpPointGrid::scan(const BitMap& map, int position, int line, int step, int goalDistance) {
    constexpr int ADVANCE = 63;
    for (int base = 0;; base += ADVANCE) {
        const int from = step > 0 ? position + base : position - base - ADVANCE;
        const std::uint64_t above = map.read(from, line - 1);
        const std::uint64_t blocked = ~map.read(from, line);
        const std::uint64_t below = map.read(from, line + 1);
        std::uint64_t stop;
        int steps;
        if (step > 0) {
            // the lowest bit is the current cell
            stop = (((~above << 1) & above) | ((~below << 1) & below) | blocked) & ~std::uint64_t{1};
            steps = stop != 0 ? trailingZeros(stop) : ADVANCE;
        } else {
            // the highest bit is the current cell
            stop = (((~above >> 1) & above) | ((~below >> 1) & below) | blocked) & ~(std::uint64_t{1} << 63);
            steps = stop != 0 ? leadingZeros(stop) : ADVANCE;
        }
        if (goalDistance <= base + steps) return goalDistance;
        if (stop != 0) {
            const std::uint64_t bit = step > 0 ? std::uint64_t{1} << steps : std::uint64_t{1} << (63 - steps);
            return (blocked & bit) != 0 ? 0 : base + steps;
        }
    }
}

}  // namespace msjps
