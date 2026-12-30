#pragma once

#include <string>
#include <vector>

#include "Grid.h"

// Reader for the map and scenario files of the MovingAI benchmarks (https://movingai.com/benchmarks/).
namespace movingai {

struct Query {
    msjps::Vertex start;
    msjps::Vertex goal;
};

// '.', 'G' and 'S' are traversable; '@', 'O', 'T' and 'W' are blocked. Throws std::runtime_error on malformed files.
msjps::Grid loadMap(const std::string& path);

// Queries of a .scen file whose endpoints are traversable, in file order. The optimal lengths stored in the file are
// ignored.
std::vector<Query> loadScenario(const std::string& path, const msjps::Grid& grid);

}  // namespace movingai
