#include "MSJPS.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>

namespace msjps {

namespace {

const double SQRT2 = std::sqrt(2.0);
constexpr double COST_TOLERANCE = 1e-6;  // of the bound maxCost

double octileDistance(const Vertex& a, const Vertex& b) {
    const int dx = std::abs(a.x - b.x), dy = std::abs(a.y - b.y);
    const int diagonal = std::min(dx, dy);
    return SQRT2 * diagonal + std::max(dx, dy) - diagonal;
}

}  // namespace

MSJPS::MSJPS(const JumpPointGrid& grid)
    : grid_(grid), visited_(static_cast<std::size_t>(grid.width()) * grid.height(), 0) {}

void MSJPS::start(const Vertex& s, const Vertex& g, int k) {
    if (k < 0) throw std::invalid_argument("MSJPS: negative cap");
    for (std::size_t state : touched_) expansions_[state] = 0;
    touched_.clear();
    labels_.clear();
    open_.clear();
    stats_ = Stats{};
    g_ = g;
    cap_ = k;
    reported_ = 0;
    pending_ = NONE;
    if (cap_ != NO_CAP) expansions_.resize(9 * visited_.size(), 0);
    if (grid_.areConnected(s, g)) insert(s, Vertex(0, 0), 0.0, NONE);
}

std::optional<Route> MSJPS::next(double maxCost) {
    if (cap_ != NO_CAP && reported_ == cap_) return std::nullopt;
    if (pending_ != NONE) {
        expand(pending_);
        pending_ = NONE;
    }
    while (!open_.empty() && open_.front().f <= maxCost + COST_TOLERANCE) {
        stats_.maxOpen = std::max(stats_.maxOpen, open_.size());
        std::pop_heap(open_.begin(), open_.end());
        const int label = open_.back().label;
        open_.pop_back();
        if (cap_ != NO_CAP && !countExpansion(labels_[label])) {
            ++stats_.discarded;
            continue;
        }
        if (labels_[label].v == g_) {
            pending_ = label;
            ++reported_;
            return expandedWalk(label);
        }
        expand(label);
    }
    return std::nullopt;
}

void MSJPS::insert(const Vertex& v, const Vertex& d, double cost, int parent) {
    open_.push_back({cost + octileDistance(v, g_), cost, static_cast<int>(labels_.size())});
    std::push_heap(open_.begin(), open_.end());
    labels_.push_back({v, d, cost, parent});
    ++stats_.labels;
}

// Increases n(v, d) unless it has reached the cap; returns false in this case.
bool MSJPS::countExpansion(const Label& label) {
    const std::size_t cell = static_cast<std::size_t>(label.v.y) * grid_.width() + label.v.x;
    const std::size_t state = 9 * cell + 3 * (label.d.y + 1) + (label.d.x + 1);
    if (expansions_[state] == cap_) return false;
    if (expansions_[state]++ == 0) touched_.push_back(state);
    return true;
}

void MSJPS::expand(int label) {
    ++stats_.expanded;
    const Label current = labels_[label];
    const JumpPointGrid::Directions directions = grid_.successorDirections(current.v, current.d);
    for (int i = 0; i < directions.count; ++i) {
        const Vertex d = directions.direction[i];
        const std::optional<Vertex> u = grid_.jump(current.v, d, g_);
        if (!u) continue;
        const int steps = std::max(std::abs(u->x - current.v.x), std::abs(u->y - current.v.y));
        insert(*u, d, current.cost + steps * (isDiagonal(d) ? SQRT2 : 1.0), label);
    }
}

// Replaces the macro-edges of the macro-walk by the moves that they represent.
Route MSJPS::expandedWalk(int label) {
    Route route;
    for (int i = label; labels_[i].parent != NONE; i = labels_[i].parent) {
        const Label& to = labels_[i];
        const Vertex back(-to.d.x, -to.d.y);
        for (Vertex v = to.v; v != labels_[to.parent].v; v = v + back) {
            route.walk.push_back(v);
            ++(isDiagonal(to.d) ? route.diagonal : route.straight);
        }
    }
    route.walk.push_back(labels_.front().v);
    std::reverse(route.walk.begin(), route.walk.end());
    route.cost = route.straight + SQRT2 * route.diagonal;

    if (++walk_ == std::numeric_limits<int>::max()) {
        std::fill(visited_.begin(), visited_.end(), 0);
        walk_ = 1;
    }
    for (const Vertex& v : route.walk) {
        int& last = visited_[static_cast<std::size_t>(v.y) * grid_.width() + v.x];
        if (last == walk_) route.simple = false;
        last = walk_;
    }
    return route;
}

}  // namespace msjps
