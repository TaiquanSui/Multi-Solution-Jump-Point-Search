#pragma once

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <functional>
#include <limits>
#include <map>
#include <queue>
#include <tuple>
#include <utility>
#include <vector>

#include "Grid.h"

// Independent reference for tests and for `msjps_benchmark --verify`. It does not use JPS: walks are compared by
// reduced crossing words, and the classes are enumerated by a homotopy-augmented search over single moves.
namespace reference {

using msjps::Grid;
using msjps::Vertex;

inline bool isFree(const Grid& grid, int x, int y) {
    return y >= 0 && y < static_cast<int>(grid.size()) && x >= 0 && x < static_cast<int>(grid[y].size()) &&
           grid[y][x] == 0;
}

// Whether the step from a to b is a legal move under strict no-corner-cutting.
inline bool isLegalMove(const Grid& grid, const Vertex& a, const Vertex& b) {
    const int dx = std::abs(b.x - a.x), dy = std::abs(b.y - a.y);
    return dx <= 1 && dy <= 1 && dx + dy > 0 && isFree(grid, a.x, a.y) && isFree(grid, b.x, b.y) &&
           isFree(grid, a.x, b.y) && isFree(grid, b.x, a.y);
}

/**
 * Every hole, an eight-connected component of blocked cells that does not touch the border of the map, receives a
 * vertical ray that starts in one of its cells (x, y) and runs upward at the horizontal offset between x and x + 1/2,
 * with distinct offsets for the holes of a column. A walk is described by the rays that it crosses, with orientation.
 * After adjacent inverse crossings are cancelled, two walks between the same cells are homotopic if and only if their
 * words are equal.
 *
 * Reduced words are stored as nodes of a tree: appending the inverse of the last letter leads back to the parent.
 */
class HomotopyReference {
public:
    static constexpr int EMPTY_WORD = 0;
    static constexpr int NO_CAP = std::numeric_limits<int>::max();

    struct Class {
        int word;
        double cost;  // least cost of a walk in the class
    };

    explicit HomotopyReference(const Grid& grid)
        : grid_(grid), width_(grid.empty() ? 0 : static_cast<int>(grid[0].size())), rays_(width_) {
        std::vector<char> seen(grid.size() * width_, 0);
        for (int y = 0; y < static_cast<int>(grid.size()); ++y) {
            for (int x = 0; x < width_; ++x) {
                if (isFree(grid, x, y) || seen[index(x, y)]) continue;
                bool touchesBorder = false;
                std::vector<Vertex> stack{Vertex(x, y)};
                seen[index(x, y)] = 1;
                while (!stack.empty()) {
                    const Vertex v = stack.back();
                    stack.pop_back();
                    touchesBorder |= v.x == 0 || v.y == 0 || v.x + 1 == width_ || v.y + 1 == height();
                    for (int ny = v.y - 1; ny <= v.y + 1; ++ny) {
                        for (int nx = v.x - 1; nx <= v.x + 1; ++nx) {
                            if (nx < 0 || ny < 0 || nx >= width_ || ny >= height()) continue;
                            if (isFree(grid, nx, ny) || seen[index(nx, ny)]) continue;
                            seen[index(nx, ny)] = 1;
                            stack.emplace_back(nx, ny);
                        }
                    }
                }
                if (!touchesBorder) rays_[x].emplace_back(y, ++holes_);
            }
        }
    }

    int holes() const { return holes_; }

    // The reduced word after the move from a to b.
    int append(int word, const Vertex& a, const Vertex& b) {
        // A move between columns x and x + 1 crosses the rays of column x that start below it, in order of offset.
        if (b.x > a.x) {
            for (auto ray = rays_[a.x].begin(); ray != rays_[a.x].end(); ++ray) {
                if (a.y < ray->first) word = append(word, ray->second);
            }
        } else if (b.x < a.x) {
            for (auto ray = rays_[b.x].rbegin(); ray != rays_[b.x].rend(); ++ray) {
                if (b.y < ray->first) word = append(word, -ray->second);
            }
        }
        return word;
    }

    int wordOf(const std::vector<Vertex>& walk) {
        int word = EMPTY_WORD;
        for (std::size_t i = 1; i < walk.size(); ++i) word = append(word, walk[i - 1], walk[i]);
        return word;
    }

    // The classes of s-g walks in nondecreasing order of cost, up to maxCost. With a cap k, k cheapest ones.
    std::vector<Class> classes(const Vertex& s, const Vertex& g, int k, double maxCost) {
        using State = std::pair<std::size_t, int>;            // cell and word
        using Entry = std::tuple<double, double, State>;      // f, cost, state
        std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> open;
        std::map<State, double> best;
        std::map<std::size_t, int> expansions;
        std::vector<Class> result;
        const auto offer = [&](const Vertex& v, int word, double cost) {
            const double f = cost + octileDistance(v, g);
            if (f > maxCost + TOLERANCE) return;
            const State state(index(v.x, v.y), word);
            const auto [it, inserted] = best.emplace(state, cost);
            if (!inserted && it->second <= cost + TOLERANCE) return;
            it->second = cost;
            open.emplace(f, cost, state);
        };
        offer(s, EMPTY_WORD, 0.0);
        while (!open.empty() && static_cast<int>(result.size()) < k) {
            const auto [f, cost, state] = open.top();
            open.pop();
            if (cost > best.at(state)) continue;
            if (k != NO_CAP && expansions[state.first]++ >= k) continue;
            const Vertex v(static_cast<int>(state.first % width_), static_cast<int>(state.first / width_));
            if (v == g) result.push_back({state.second, cost});
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dx = -1; dx <= 1; ++dx) {
                    const Vertex u(v.x + dx, v.y + dy);
                    if (!isLegalMove(grid_, v, u)) continue;
                    offer(u, append(state.second, v, u), cost + (dx != 0 && dy != 0 ? std::sqrt(2.0) : 1.0));
                }
            }
        }
        return result;
    }

private:
    static constexpr double TOLERANCE = 1e-6;

    const Grid& grid_;
    int width_;
    int holes_ = 0;
    std::vector<std::vector<std::pair<int, int>>> rays_;  // per column: row of the first cell and number of the hole
    std::vector<int> parent_{0}, letter_{0};              // per word
    std::map<std::pair<int, int>, int> child_;            // of a word by a letter

    int height() const { return static_cast<int>(grid_.size()); }
    std::size_t index(int x, int y) const { return static_cast<std::size_t>(y) * width_ + x; }

    static double octileDistance(const Vertex& a, const Vertex& b) {
        const int dx = std::abs(a.x - b.x), dy = std::abs(a.y - b.y);
        return std::abs(dx - dy) + std::sqrt(2.0) * (dx < dy ? dx : dy);
    }

    int append(int word, int letter) {
        if (letter_[word] == -letter) return parent_[word];
        const auto [it, inserted] = child_.emplace(std::make_pair(word, letter), static_cast<int>(parent_.size()));
        if (inserted) {
            parent_.push_back(word);
            letter_.push_back(letter);
        }
        return it->second;
    }
};

}  // namespace reference
