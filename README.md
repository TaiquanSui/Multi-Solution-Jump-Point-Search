# Multi-Solution Jump Point Search (MS-JPS)

C++ implementation of the paper

> **Homotopy-Class Enumeration with Multi-Solution Jump Point Search**

MS-JPS enumerates different routes between two cells of an eight-connected grid map, cheapest first. Two walks count as
the same route if one can be deformed into the other without crossing an obstacle, that is, if they are homotopic. Under
strict no-corner-cutting, the pruning rules of Jump Point Search (JPS) retain exactly one walk in every homotopy class,
and this walk has the least cost in its class. MS-JPS is therefore a best-first search over JPS successors that does not
stop at the goal: every further arrival is a new class. It needs no topological signatures and no preprocessing beyond a
packed copy of the map.

## Build

Requires CMake 3.14 or later and a C++17 compiler. There are no other dependencies.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure   # --test-dir needs CMake 3.20 or later
```

## Use as a library

Link the CMake target `msjps`, or add the files in `src/` to your project.

```cpp
#include <cstdio>

#include "JumpPointGrid.h"
#include "MSJPS.h"

int main() {
    // grid[y][x]: 0 = traversable, anything else = blocked; rows increase downward
    const msjps::Grid grid = {
        {0, 0, 0, 0, 0},
        {0, 0, 1, 0, 0},
        {0, 0, 0, 0, 0},
        {0, 0, 0, 0, 0},
    };

    const msjps::JumpPointGrid jumpPoints(grid);  // built once per map; the grid is not needed afterwards
    msjps::MSJPS search(jumpPoints);

    // the two cheapest routes from (x, y) = (0, 1) to (4, 1), one on each side of the obstacle
    int routes = 0;
    search.start({0, 1}, {4, 1}, 2);
    while (const auto route = search.next()) {
        ++routes;
        std::printf("cost %.3f:", route->cost);
        for (const msjps::Vertex& v : route->walk) std::printf(" (%d,%d)", v.x, v.y);
        std::printf("\n");
    }
    return routes == 2 ? 0 : 1;
}
```

`start(s, g, k)` begins an enumeration and `next()` returns one route after the other. There are two ways to bound it:

- **A number of routes.** With a cap `k`, no state is expanded more than `k` times, and the search ends after `k`
  routes. The i-th route has the i-th smallest class cost.
- **A cost.** `next(maxCost)` returns nothing once every further class costs more than `maxCost`; the enumeration can be
  continued with a larger bound. Together with `start(s, g)`, which sets no cap, this yields all classes up to a cost.
  Their number can grow exponentially with the cost.

If the map has an obstacle that can be circled, there are infinitely many classes, because every further round is a new
one. A loop over `next()` with neither a cap nor a cost bound then never ends.

For the same reason, a route may visit a cell twice; `Route::simple` tells whether it does not. A class can contain a
simple path although its cheapest walk is not simple, so skipping the non-simple routes does not enumerate exactly the
classes that contain a simple path.

An `MSJPS` object reuses its memory between queries and must not be used by several threads at once. Any number of
objects can share one `JumpPointGrid`.

**Movement.** Straight moves cost 1 and diagonal moves cost √2. A diagonal move is legal only if both adjacent cardinal
cells are traversable (strict no-corner-cutting); the theory relies on this rule.

## Run on benchmark maps

`msjps_benchmark` reads the map and scenario files of the [MovingAI benchmarks](https://movingai.com/benchmarks/):

```bash
./build/msjps_benchmark examples/figure1.map examples/figure1.map.scen --verify
```

It prints the preprocessing time, the mean number of labels per query, and the mean query time. Options:

| Option | Effect |
|---|---|
| `--k K` | routes per query, also the cap of the search (default 10) |
| `--runs N` | number of timed preprocessing runs and timed passes over the queries (default 5); medians are reported |
| `--verify` | check legality, costs and pairwise different classes against a homotopy-augmented search (slow) |
| `--csv FILE` | write the cost and the numbers of straight and diagonal moves of every route |

## Relation to the paper

| Paper | Code |
|---|---|
| Natural and forced neighbors, jump points, macro-edges | `src/JumpPointGrid.*` |
| MS-JPS (Algorithm 1), labels, the cap k, expanded walks | `src/MSJPS.*` |
| Map and scenario reader, benchmark program, reference enumeration with crossing words | `tools/` |
| Checks of the definitions, of the enumeration and of the cap | `test/msjps_test.cpp` |

This is a cleaned-up version of the implementation used in the experiments. On the same grids, it returns the same
routes in the same order and creates and expands the same number of labels on all 30,600 queries with k = 10. On all 409
queries whose enumeration up to 1.1 times the shortest-path cost was completed, it finds the same number of classes with
the same number of labels. The times in the paper were measured with the original implementation. The baselines are not
part of this repository.

The map reader follows the benchmark convention that water (`W`) is blocked. The experiments treated it as traversable,
which matters only for the Warcraft III maps.

## Citation

The BibTeX entry will be added when the paper is published.

## License

[MIT](LICENSE)
