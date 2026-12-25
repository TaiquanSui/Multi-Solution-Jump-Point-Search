#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "Grid.h"

namespace msjps {

/**
 * The successor rule of Jump Point Search on an eight-connected grid with strict no-corner-cutting: a diagonal move is
 * legal only if both adjacent cardinal cells are traversable (see the paper, Section "Jump Point Search").
 *
 * The object is built once per map and does not refer to the grid afterwards. It stores the grid and its transpose as
 * bit maps, on which straight scans read 64 cells at a time.
 */
class JumpPointGrid {
public:
    struct Directions {
        std::array<Vertex, 8> direction;
        int count = 0;
        void add(int x, int y) { direction[count++] = Vertex(x, y); }
    };

    // Throws std::invalid_argument if the rows of the grid differ in width.
    explicit JumpPointGrid(const Grid& grid);

    int width() const { return rows_.length; }
    int height() const { return columns_.length; }
    bool isTraversable(const Vertex& v) const;
    // whether both cells are traversable and a walk between them exists
    bool areConnected(const Vertex& a, const Vertex& b) const;

    // The natural and forced directions at the state (v, d), where d is the incoming direction; all directions if
    // d = (0, 0). Moves in these directions may be blocked.
    Directions successorDirections(const Vertex& v, const Vertex& d) const;

    // The jump point reached from v in direction d with goal g, if there is one. Both v and g must be traversable.
    std::optional<Vertex> jump(const Vertex& v, const Vertex& d, const Vertex& g) const;

private:
    // One bit per cell, 1 = traversable, with a margin of blocked cells on every side.
    struct BitMap {
        int length = 0;  // cells per line
        std::size_t wordsPerLine = 0;
        std::vector<std::uint64_t> words;

        BitMap(int length, int lines);
        void setTraversable(int position, int line);
        bool isTraversable(int position, int line) const;
        // The 64 cells from `position` on, the first one in the lowest bit.
        std::uint64_t read(int position, int line) const;
    };

    BitMap rows_;     // lines are rows
    BitMap columns_;  // lines are columns
    std::vector<int> component_;  // connected component per cell, row-major; -1: blocked

    static int scan(const BitMap& map, int position, int line, int step, int goalDistance);
    int scan(const Vertex& v, const Vertex& d, const Vertex& g) const;
    bool isFree(int x, int y) const { return rows_.isTraversable(x, y); }
};

}  // namespace msjps
