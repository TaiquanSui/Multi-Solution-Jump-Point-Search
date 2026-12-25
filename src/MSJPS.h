#pragma once

#include <cstddef>
#include <limits>
#include <optional>
#include <vector>

#include "Grid.h"
#include "JumpPointGrid.h"

namespace msjps {

// The canonical walk of a homotopy class of s-g walks, which is a least-cost member of the class.
struct Route {
    std::vector<Vertex> walk;  // all cells, including s and g
    int straight = 0;          // number of straight moves
    int diagonal = 0;          // number of diagonal moves
    double cost = 0.0;         // straight + sqrt(2) * diagonal
    bool simple = true;        // whether no cell repeats
};

/**
 * Multi-Solution Jump Point Search (MS-JPS): enumerates the homotopy classes of walks between two cells in
 * nondecreasing order of cost (Algorithm 1 of the paper).
 *
 * MS-JPS is Jump Point Search without duplicate detection that does not stop at the goal. A label is a macro-walk,
 * given by its last state (v, d), its cost and its parent label. Labels are never merged, and no topological signature
 * is needed: JPS pruning leaves exactly one walk in every homotopy class, so every label at g that leaves OPEN is a new
 * class.
 *
 * Usage: start(s, g), then next() for one route after the other. The search resumes where the previous call stopped.
 *
 * If obstacles enclosed by free space can be circled, there are infinitely many classes, since every further round is a
 * new class. Without a cap, the number of labels can grow exponentially with the cost. A cap k bounds the search to k
 * expansions per state and to k routes; the i-th route still has the i-th smallest class cost.
 *
 * The object keeps a reusable workspace, so it must not be used by several threads at once; any number of objects can
 * share one JumpPointGrid.
 */
class MSJPS {
public:
    static constexpr int NO_CAP = 0;
    static constexpr double INF = std::numeric_limits<double>::infinity();

    // Counters since the last call of start().
    struct Stats {
        std::size_t labels = 0;     // labels created, including the one at s
        std::size_t expanded = 0;   // labels expanded
        std::size_t discarded = 0;  // labels discarded by the cap
        std::size_t maxOpen = 0;    // maximum size of OPEN
    };

    // The grid must outlive this object.
    explicit MSJPS(const JumpPointGrid& grid);

    // Starts the enumeration of the routes from s to g with a cap k >= 1 or NO_CAP. There is no route if s or g is
    // blocked or outside the grid, or if g is unreachable from s.
    void start(const Vertex& s, const Vertex& g, int k = NO_CAP);

    // The next route, or nothing if there is no further class, if k routes have been returned, or if every further
    // class costs more than maxCost. In the last case, the enumeration can be continued with a larger bound.
    std::optional<Route> next(double maxCost = INF);

    const Stats& stats() const { return stats_; }

private:
    static constexpr int NONE = -1;

    struct Label {
        Vertex v;
        Vertex d;  // incoming direction; (0, 0) at the start
        double cost;
        int parent;  // index in labels_
    };

    struct Entry {
        double f;
        double cost;
        int label;
        // Order of the heap, whose maximum is popped: least f first, and the largest cost among equal f.
        bool operator<(const Entry& other) const { return f != other.f ? f > other.f : cost < other.cost; }
    };

    void insert(const Vertex& v, const Vertex& d, double cost, int parent);
    bool countExpansion(const Label& label);
    void expand(int label);
    Route expandedWalk(int label);

    const JumpPointGrid& grid_;
    Stats stats_;

    // the current query
    Vertex g_;
    int cap_ = NO_CAP;
    int reported_ = 0;
    int pending_ = NONE;  // the label of the last route, which is expanded by the next call of next()

    // workspace
    std::vector<Label> labels_;
    std::vector<Entry> open_;      // binary heap
    std::vector<int> expansions_;  // n(v, d), used with a cap only; zero except at touched_
    std::vector<std::size_t> touched_;
    std::vector<int> visited_;  // per cell: number of the last returned walk through it, to recognize simple walks
    int walk_ = 0;
};

}  // namespace msjps
