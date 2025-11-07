#ifndef SOLVERS_H
#define SOLVERS_H

#include <vector>
#include <ilcplex/cplex.h>
#include "qinstance.h"
#include "pricing.h"
#include "master.h"
#include "solverstats.h"




SolverStats solveCPR(qinstance* pb, int);   // ancienne version si tu veux la garder
SolverStats solveCPR(qinstance* pb, int par_pricing); // nouvelle version

//void solveqpSD(qinstance* pb, int par_master, int par_pricing, CPXENVptr env, mastersolver * master, subsolver * sub);
SolverStats solveCPR(qinstance* pb, int);
//int solveqpCRSD(qinstance* pb, int par_master, int par_pricing, CPXENVptr env, mastersolver * master, subsolver * sub, vector<double> & x0, vector<double> & xk);
void shuffle_array(int*, int);//randomly permutes array of size n if integers
#endif
