// Runs MS-JPS on a MovingAI map and scenario file.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "HomotopyReference.h"
#include "JumpPointGrid.h"
#include "MSJPS.h"
#include "MovingAI.h"

namespace {

using Clock = std::chrono::steady_clock;

double secondsSince(Clock::time_point start) { return std::chrono::duration<double>(Clock::now() - start).count(); }

double median(std::vector<double> values) {
    std::sort(values.begin(), values.end());
    const std::size_t half = values.size() / 2;
    return values.size() % 2 == 1 ? values[half] : 0.5 * (values[half - 1] + values[half]);
}

struct Options {
    std::string map, scenario, csv;
    int k = 10;
    int runs = 5;
    bool verify = false;
};

const char* const USAGE =
    "usage: msjps_benchmark <map> <scen> [--k K] [--runs N] [--verify] [--csv FILE]\n"
    "  --k K       routes per query, also the cap of the search (default 10)\n"
    "  --runs N    timed preprocessing runs and timed passes over the queries (default 5)\n"
    "  --verify    check the routes of every query against a homotopy-augmented search (slow)\n"
    "  --csv FILE  write cost and shape of every route\n";

Options parse(int argc, char** argv) {
    Options options;
    std::vector<std::string> files;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--verify") options.verify = true;
        else if (arg == "--k" && i + 1 < argc) options.k = std::max(1, std::atoi(argv[++i]));
        else if (arg == "--runs" && i + 1 < argc) options.runs = std::max(1, std::atoi(argv[++i]));
        else if (arg == "--csv" && i + 1 < argc) options.csv = argv[++i];
        else if (arg.rfind("--", 0) == 0) throw std::invalid_argument("unknown or incomplete option: " + arg);
        else files.push_back(arg);
    }
    if (files.size() != 2) throw std::invalid_argument("a map file and a scenario file are required");
    options.map = files[0];
    options.scenario = files[1];
    return options;
}

// Whether the routes are legal walks of different classes with the k smallest class costs.
bool isCorrect(const msjps::Grid& grid, reference::HomotopyReference& reference, const movingai::Query& query, int k,
               const std::vector<msjps::Route>& routes) {
    const auto classes = reference.classes(query.start, query.goal, k, msjps::MSJPS::INF);
    if (classes.size() != routes.size()) return false;
    std::set<int> words;
    for (std::size_t i = 0; i < routes.size(); ++i) {
        const auto& walk = routes[i].walk;
        if (walk.front() != query.start || walk.back() != query.goal) return false;
        for (std::size_t j = 1; j < walk.size(); ++j) {
            if (!reference::isLegalMove(grid, walk[j - 1], walk[j])) return false;
        }
        if (std::abs(routes[i].cost - classes[i].cost) > 1e-6) return false;
        if (!words.insert(reference.wordOf(walk)).second) return false;
    }
    return true;
}

int run(const Options& options) {
    const msjps::Grid grid = movingai::loadMap(options.map);
    const std::vector<movingai::Query> queries = movingai::loadScenario(options.scenario, grid);

    std::vector<double> times;
    for (int i = 0; i < options.runs; ++i) {
        const auto start = Clock::now();
        const msjps::JumpPointGrid timed(grid);
        times.push_back(secondsSince(start));
    }
    const double preprocessing = median(times);

    const msjps::JumpPointGrid jumpPoints(grid);
    long long cells = 0;
    for (const auto& row : grid) cells += std::count(row.begin(), row.end(), 0);
    std::printf("map            %d x %d, %lld traversable cells, %d holes\n", jumpPoints.width(), jumpPoints.height(),
                cells, reference::HomotopyReference(grid).holes());
    std::printf("preprocessing  %.3f ms\n", 1e3 * preprocessing);
    if (queries.empty()) {
        std::printf("no queries\n");
        return 0;
    }

    // Untimed pass: counters, checks, and warm-up of the workspace.
    msjps::MSJPS search(jumpPoints);
    std::ofstream csv;
    if (!options.csv.empty()) {
        csv.open(options.csv);
        if (!csv) throw std::runtime_error("cannot write " + options.csv);
        csv.precision(12);
        csv << "query,start_x,start_y,goal_x,goal_y,rank,cost,straight,diagonal,simple\n";
    }
    std::unique_ptr<reference::HomotopyReference> reference;
    if (options.verify) reference = std::make_unique<reference::HomotopyReference>(grid);
    long long classes = 0, labels = 0, wrong = 0;
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const movingai::Query& query = queries[i];
        std::vector<msjps::Route> routes;
        search.start(query.start, query.goal, options.k);
        while (auto route = search.next()) {
            routes.push_back(std::move(*route));
            if (!csv.is_open()) continue;
            const msjps::Route& r = routes.back();
            csv << i << ',' << query.start.x << ',' << query.start.y << ',' << query.goal.x << ',' << query.goal.y
                << ',' << routes.size() << ',' << r.cost << ',' << r.straight << ',' << r.diagonal << ',' << r.simple
                << '\n';
        }
        classes += static_cast<long long>(routes.size());
        labels += static_cast<long long>(search.stats().labels);
        if (options.verify && !isCorrect(grid, *reference, query, options.k, routes)) ++wrong;
    }

    times.clear();
    std::size_t outputCells = 0;  // keeps the searches observable
    for (int i = 0; i < options.runs; ++i) {
        const auto start = Clock::now();
        for (const auto& query : queries) {
            search.start(query.start, query.goal, options.k);
            while (const auto route = search.next()) outputCells += route->walk.size();
        }
        times.push_back(secondsSince(start));
    }
    const double count = static_cast<double>(queries.size());
    std::printf("queries        %zu, %lld routes for k = %d\n", queries.size(), classes, options.k);
    std::printf("labels         %.2f per query (mean)\n", static_cast<double>(labels) / count);
    std::printf("query time     %.3f us (mean, for all routes of a query)\n", 1e6 * median(times) / count);
    if (outputCells == 0) std::printf("no query has a route\n");
    if (options.verify) {
        if (wrong == 0) std::printf("verification   all routes are correct\n");
        else std::printf("verification   %lld queries with WRONG ROUTES\n", wrong);
    }
    return wrong == 0 ? 0 : 1;
}

}  // namespace

int main(int argc, char** argv) {
    Options options;
    try {
        options = parse(argc, argv);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "%s\n%s", e.what(), USAGE);
        return 2;
    }
    try {
        return run(options);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
