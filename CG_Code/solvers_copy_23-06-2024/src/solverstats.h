#ifndef SOLVERSTATS_H
#define SOLVERSTATS_H

#include <vector>

struct SolverStats {
    std::vector<std::vector<char>> solver_sequence;
    std::vector<int> count_Q;
    std::vector<int> count_C;
    std::vector<int> first_C_index;
    std::vector<int> last_Q_index;
    std::vector<int> nb_columm;
};

#endif
