#pragma once

#include <vector>

namespace msjps {

// A cell of the grid: x is the column, y is the row, rows increase downward. Also used for directions, whose
// coordinates are -1, 0 or 1; (0, 0) stands for no direction.
struct Vertex {
    int x = 0;
    int y = 0;

    Vertex() = default;
    constexpr Vertex(int x, int y) : x(x), y(y) {}

    friend constexpr bool operator==(const Vertex& a, const Vertex& b) { return a.x == b.x && a.y == b.y; }
    friend constexpr bool operator!=(const Vertex& a, const Vertex& b) { return !(a == b); }
    friend constexpr Vertex operator+(const Vertex& a, const Vertex& b) { return Vertex(a.x + b.x, a.y + b.y); }
    friend constexpr Vertex operator*(int steps, const Vertex& d) { return Vertex(steps * d.x, steps * d.y); }
};

constexpr bool isDiagonal(const Vertex& direction) { return direction.x != 0 && direction.y != 0; }

// grid[y][x] == 0: traversable; any other value: blocked. All rows have the same width.
using Grid = std::vector<std::vector<int>>;

}  // namespace msjps
