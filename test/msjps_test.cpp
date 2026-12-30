// Tests of the jump points and of MS-JPS, against definitions evaluated directly on the cells and against a search that
// tells homotopy classes apart by crossing words. No test framework is needed; the exit code is 0 iff all checks pass.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <optional>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "HomotopyReference.h"
#include "JumpPointGrid.h"
#include "MSJPS.h"

using msjps::Grid;
using msjps::isDiagonal;
using msjps::JumpPointGrid;
using msjps::MSJPS;
using msjps::Route;
using msjps::Vertex;
using reference::HomotopyReference;
using reference::isFree;
using reference::isLegalMove;

namespace {

int failures = 0;

#define CHECK(condition)                                                        \
    do {                                                                        \
        if (!(condition) && ++failures <= 20) {                                 \
            std::printf("%s:%d: failed: %s\n", __FILE__, __LINE__, #condition); \
        }                                                                       \
    } while (false)

Grid parse(const std::vector<std::string>& rows) {
    Grid grid;
    for (const auto& row : rows) {
        grid.emplace_back();
        for (char c : row) grid.back().push_back(c == '.' ? 0 : 1);
    }
    return grid;
}

Grid randomGrid(std::mt19937& rng, int width, int height, double density) {
    std::bernoulli_distribution blocked(density);
    Grid grid(height, std::vector<int>(width, 0));
    for (auto& row : grid)
        for (int& cell : row) cell = blocked(rng) ? 1 : 0;
    return grid;
}

std::vector<Vertex> freeCells(const Grid& grid) {
    std::vector<Vertex> cells;
    for (int y = 0; y < static_cast<int>(grid.size()); ++y)
        for (int x = 0; x < static_cast<int>(grid[0].size()); ++x)
            if (isFree(grid, x, y)) cells.emplace_back(x, y);
    return cells;
}

const Vertex DIRECTIONS[] = {{1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1}};

// ---- the paper's definitions, evaluated naively ----

bool isLegal(const Grid& grid, const Vertex& v, const Vertex& d) { return isLegalMove(grid, v, v + d); }

bool isForced(const Grid& grid, const Vertex& v, const Vertex& d, const Vertex& next) {
    if (isDiagonal(d)) return false;
    for (int side : {-1, 1}) {
        const Vertex n = d.x != 0 ? Vertex(0, side) : Vertex(side, 0);
        if (next != n && next != n + d) continue;
        const Vertex beside = v + n, behind(beside.x - d.x, beside.y - d.y);
        return isFree(grid, beside.x, beside.y) && !isFree(grid, behind.x, behind.y);
    }
    return false;
}

bool isNatural(const Vertex& d, const Vertex& next) {
    return next == d || (isDiagonal(d) && (next == Vertex(d.x, 0) || next == Vertex(0, d.y)));
}

std::optional<Vertex> jumpByDefinition(const Grid& grid, Vertex v, const Vertex& d, const Vertex& g) {
    while (isLegal(grid, v, d)) {
        v = v + d;
        if (v == g) return v;
        for (const Vertex& next : DIRECTIONS) {
            if (isForced(grid, v, d, next)) return v;
        }
        if (!isDiagonal(d)) continue;
        if (jumpByDefinition(grid, v, Vertex(d.x, 0), g) || jumpByDefinition(grid, v, Vertex(0, d.y), g)) return v;
    }
    return std::nullopt;
}

// Whether no move of the walk is pruned.
bool isCanonical(const Grid& grid, const std::vector<Vertex>& walk) {
    for (std::size_t i = 1; i < walk.size(); ++i) {
        const Vertex step(walk[i].x - walk[i - 1].x, walk[i].y - walk[i - 1].y);
        if (!isLegal(grid, walk[i - 1], step)) return false;
        if (i < 2) continue;
        const Vertex before(walk[i - 1].x - walk[i - 2].x, walk[i - 1].y - walk[i - 2].y);
        if (!isNatural(before, step) && !isForced(grid, walk[i - 1], before, step)) return false;
    }
    return true;
}

// ---- checks ----

void checkRoute(const Grid& grid, const Route& route, const Vertex& s, const Vertex& g) {
    CHECK(!route.walk.empty() && route.walk.front() == s && route.walk.back() == g);
    CHECK(isCanonical(grid, route.walk));
    int straight = 0, diagonal = 0;
    std::set<std::pair<int, int>> cells;
    for (std::size_t i = 0; i < route.walk.size(); ++i) {
        const Vertex& v = route.walk[i];
        cells.emplace(v.x, v.y);
        if (i > 0) ++(v.x != route.walk[i - 1].x && v.y != route.walk[i - 1].y ? diagonal : straight);
    }
    CHECK(route.straight == straight && route.diagonal == diagonal);
    CHECK(std::abs(route.cost - (straight + std::sqrt(2.0) * diagonal)) <= 1e-9);
    CHECK(route.simple == (cells.size() == route.walk.size()));
}

std::map<int, double> costsByWord(const std::vector<HomotopyReference::Class>& classes) {
    std::map<int, double> costs;
    for (const auto& c : classes) costs.emplace(c.word, c.cost);
    return costs;
}

// Without a cap, MS-JPS reports exactly the classes up to a cost bound, each once and at its least cost.
void checkWindow(const Grid& grid, HomotopyReference& reference, MSJPS& search, const Vertex& s, const Vertex& g,
                 double maxCost) {
    const auto classes = reference.classes(s, g, HomotopyReference::NO_CAP, maxCost);
    const std::map<int, double> expected = costsByWord(classes);
    CHECK(expected.size() == classes.size());
    std::map<int, double> found;
    double last = 0.0;
    search.start(s, g);
    for (double bound : {0.5 * maxCost, maxCost}) {  // the search can be continued with a larger bound
        while (const auto route = search.next(bound)) {
            checkRoute(grid, *route, s, g);
            CHECK(route->cost >= last - 1e-9 && route->cost <= bound + 1e-5);
            last = route->cost;
            CHECK(found.emplace(reference.wordOf(route->walk), route->cost).second);
        }
    }
    CHECK(found.size() == expected.size());
    for (const auto& [word, cost] : found) {
        const auto it = expected.find(word);
        CHECK(it != expected.end() && std::abs(it->second - cost) <= 1e-6);
    }
}

// With a cap k, the i-th route has the i-th smallest class cost, and the search ends.
void checkCap(const Grid& grid, HomotopyReference& reference, MSJPS& search, const Vertex& s, const Vertex& g, int k) {
    const auto expected = reference.classes(s, g, k, MSJPS::INF);
    std::set<int> words;
    std::size_t count = 0;
    search.start(s, g, k);
    while (const auto route = search.next()) {
        checkRoute(grid, *route, s, g);
        CHECK(words.insert(reference.wordOf(route->walk)).second);
        CHECK(count < expected.size() && std::abs(expected[count].cost - route->cost) <= 1e-6);
        ++count;
    }
    CHECK(count == expected.size());
    CHECK(!search.next());
}

// ---- tests ----

void testFigure1() {
    const Grid grid = parse({"..........",
                             "....##....",
                             "....##....",
                             "..........",
                             "....##....",
                             "....##....",
                             ".........."});
    const Vertex s(0, 3), g(9, 4);
    const JumpPointGrid jumpPoints(grid);
    HomotopyReference reference(grid);
    MSJPS search(jumpPoints);
    CHECK(reference.holes() == 2);
    // walks 1, 2 and 3 of the figure
    const std::pair<int, int> expected[] = {{8, 1}, {4, 5}, {4, 6}};
    search.start(s, g);
    for (const auto& [straight, diagonal] : expected) {
        const auto route = search.next();
        CHECK(route && route->straight == straight && route->diagonal == diagonal && route->simple);
    }
    // walk 4, which circles the lower obstacle once
    int found = 0;
    while (const auto route = search.next(20 + std::sqrt(2.0))) {
        found += route->straight == 20 && route->diagonal == 1 && !route->simple;
    }
    CHECK(found >= 1);
    checkWindow(grid, reference, search, s, g, 24.0);
    for (int k = 1; k <= 20; ++k) checkCap(grid, reference, search, s, g, k);
}

// The class of the figure in Section "Simple Routes": it contains a simple path, but its canonical walk is not simple.
void testNonSimpleCanonicalWalk() {
    const Grid grid = parse({"#...",
                             "#.#.",
                             "....",
                             "...#"});
    const std::vector<Vertex> simple{{0, 3}, {1, 3}, {2, 2}, {3, 2}, {3, 1}, {3, 0},
                                     {2, 0}, {1, 0}, {1, 1}, {1, 2}, {0, 2}};
    const JumpPointGrid jumpPoints(grid);
    HomotopyReference reference(grid);
    MSJPS search(jumpPoints);
    search.start({0, 3}, {0, 2});
    bool found = false;
    while (const auto route = search.next(12.0)) {
        if (reference.wordOf(route->walk) != reference.wordOf(simple)) continue;
        found = true;
        CHECK(!route->simple);
        CHECK(route->walk[1] == Vertex(1, 2) && route->walk[2] == Vertex(2, 2));
    }
    CHECK(found);
}

void testSpecialCases() {
    // no hole: one class, and the search ends without a cap
    const Grid open(5, std::vector<int>(7, 0));
    const JumpPointGrid openGrid(open);
    MSJPS search(openGrid);
    search.start({0, 0}, {6, 4});
    const auto route = search.next();
    CHECK(route && route->straight == 2 && route->diagonal == 4);
    CHECK(!search.next());
    search.start({2, 2}, {2, 2});
    const auto trivial = search.next();
    CHECK(trivial && trivial->walk == std::vector<Vertex>{Vertex(2, 2)} && trivial->cost == 0.0);
    CHECK(!search.next());

    // Blocked, outside and unreachable cells. Without the test of connectivity, the search from the left part would not
    // end, since it contains a hole.
    const Grid split = parse({"...#..", ".#.#..", "...#.."});
    const JumpPointGrid splitGrid(split);
    MSJPS splitSearch(splitGrid);
    for (const Vertex& g : {Vertex(5, 0), Vertex(1, 1), Vertex(6, 0), Vertex(0, -1)}) {
        splitSearch.start({0, 0}, g);
        CHECK(!splitSearch.next());
        splitSearch.start(g, {0, 0}, 3);
        CHECK(!splitSearch.next());
    }

    // no corner is cut
    const Grid corner = parse({".#", "#."});
    CHECK(!JumpPointGrid(corner).areConnected({0, 0}, {1, 1}));

    // degenerate and invalid input
    CHECK(!JumpPointGrid(Grid{}).isTraversable({0, 0}));
    bool rejected = false;
    try {
        JumpPointGrid ragged(Grid{{0, 0, 0}, {0, 0}});
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    CHECK(rejected);
    rejected = false;
    try {
        search.start({0, 0}, {1, 1}, -1);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    CHECK(rejected);
}

// Grids that are longer than the 64 cells read at a time
void testJumps() {
    std::mt19937 rng(20270101);
    for (int i = 0; i < 40; ++i) {
        const int width = 1 + static_cast<int>(rng() % 200), height = 1 + static_cast<int>(rng() % 200);
        const Grid grid = randomGrid(rng, width, height, i % 4 == 0 ? 0.0 : 0.3 / (1 << (i % 8)) / (1 << (i % 5)));
        const JumpPointGrid jumpPoints(grid);
        const std::vector<Vertex> cells = freeCells(grid);
        if (cells.empty()) continue;
        for (int j = 0; j < 2000; ++j) {
            const Vertex v = cells[rng() % cells.size()];
            const Vertex d = DIRECTIONS[rng() % 8];
            Vertex g = cells[rng() % cells.size()];
            const Vertex ahead = v + static_cast<int>(rng() % 150) * d;
            if (j % 2 == 0 && ahead != v && jumpPoints.isTraversable(ahead)) g = ahead;
            CHECK(jumpPoints.jump(v, d, g) == jumpByDefinition(grid, v, d, g));

            std::vector<Vertex> expected, actual;
            for (const Vertex& next : DIRECTIONS) {
                if (isNatural(d, next) || isForced(grid, v, d, next)) expected.push_back(next);
                const auto directions = jumpPoints.successorDirections(v, d);
                actual.insert(actual.end(), std::count(directions.direction.begin(),
                                                       directions.direction.begin() + directions.count, next), next);
            }
            CHECK(actual == expected);
        }
    }
}

void checkGrid(const Grid& grid, double extraCost, int maxCap) {
    const JumpPointGrid jumpPoints(grid);
    HomotopyReference reference(grid);
    MSJPS search(jumpPoints);
    const std::vector<Vertex> cells = freeCells(grid);
    for (const Vertex& s : cells) {
        for (const Vertex& g : cells) {
            search.start(s, g, 1);
            const auto shortest = search.next();
            CHECK(shortest.has_value() == jumpPoints.areConnected(s, g));
            if (!shortest) continue;
            checkWindow(grid, reference, search, s, g, shortest->cost + extraCost);
            for (int k = 1; k <= maxCap; ++k) checkCap(grid, reference, search, s, g, k);
        }
    }
}

void testAllSmallGrids() {
    for (std::uint32_t mask = 0; mask < (1u << 12); ++mask) {
        Grid grid(3, std::vector<int>(4));
        for (int i = 0; i < 12; ++i) grid[i / 4][i % 4] = (mask >> i) & 1u;
        checkGrid(grid, 9.0, 3);
    }
}

void testRandomGrids() {
    std::mt19937 rng(20270102);
    for (int i = 0; i < 25; ++i) {
        const int width = 4 + static_cast<int>(rng() % 3), height = 4 + static_cast<int>(rng() % 3);
        checkGrid(randomGrid(rng, width, height, 0.1 + 0.05 * (i % 5)), 3.0, 4);
    }
}

// Larger grids with many holes, a cap, and random queries
void testLargerGrids() {
    std::mt19937 rng(20270103);
    for (int i = 0; i < 24; ++i) {
        const Grid grid = randomGrid(rng, 30, 30, 0.02 + 0.05 * (i % 7));
        const JumpPointGrid jumpPoints(grid);
        HomotopyReference reference(grid);
        MSJPS search(jumpPoints);
        const std::vector<Vertex> cells = freeCells(grid);
        for (int j = 0; j < 12; ++j) {
            const Vertex s = cells[rng() % cells.size()], g = cells[rng() % cells.size()];
            if (jumpPoints.areConnected(s, g)) checkCap(grid, reference, search, s, g, 1 + j);
        }
    }
}

}  // namespace

int main() {
    const std::pair<const char*, void (*)()> tests[] = {
        {"figure 1", testFigure1},
        {"non-simple canonical walk", testNonSimpleCanonicalWalk},
        {"special cases", testSpecialCases},
        {"jumps", testJumps},
        {"all 4 x 3 grids", testAllSmallGrids},
        {"random grids", testRandomGrids},
        {"larger grids", testLargerGrids},
    };
    for (const auto& [name, test] : tests) {
        const int before = failures;
        test();
        std::printf("%-26s %s\n", name, failures == before ? "ok" : "FAILED");
        std::fflush(stdout);
    }
    return failures == 0 ? 0 : 1;
}
