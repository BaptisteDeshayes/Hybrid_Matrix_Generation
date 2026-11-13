
#ifndef GLOBALVARIABLES_H
#define GLOBALVARIABLES_H

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include "master.h"
#include "pricing.h"
#include "qinstance.h"

// #include "parameters.h"

// global variables

class pricing;
class master;
// class qinstance;
extern char add_qc;
extern char *output_name;
extern int maxit;
extern double BIGM;
extern double BIGM_perc;
extern double tol;
extern master *ms;
extern pricing *sub;
// extern vector <double> x0;
// extern vector <double> xk;
extern clock_t iBBSDstart, iBBSDopt, CRtimestart, CRtimestop, branchleftstart, branchleftstop, branchrightstart, branchrightstop;
extern clock_t adjuststart, adjuststop, timelimBBstart, timelimBBstop;
extern ofstream timnod;
extern double iBBSDoptdur, CRtime, branchlefttime, branchrighttime, adjusttime, timeRestart;
extern int nodesBBSD, n_pruned_infeas, n_pruned_bound, n_pruned_opt, nodesCplex, nodesCplexint, nodesBBSDint, nadjust, nleft, nright;
extern int pricingint;
// extern vector <vector <double> > sigma;
extern int prob;
extern int unbounded;
extern vector<double> xopt_BB;
extern vector<double> xopt;
extern double sol;
extern double cputime;
extern double tempo;
extern int k;
extern int dimlast;
extern double obj_mas;
// extern double* newcost;
extern double *gradf;
extern double tolerance;
// extern bool cuts;
extern ofstream output;
extern double timelim;
extern int timelim_reached;
extern int par_right_cols;
extern int par_gradientcuts;

extern char *out_path;
extern int par_write;

extern vector<double> currentsol, currenttime;
// #endif

extern double UB;
extern double LB;
// extern double dualbound;

extern double time_master;
extern double time_restart_master;
extern double time_setup_master;
extern double time_total_master;
extern double time_total_pricing;
extern double time_starting;
extern double time_clean_master;
extern double time_pricing;
extern double time_adding_grad_cuts;

extern int earlystop;

extern int populate;
extern int addallcols;
extern int masterdel;
extern int onecol;
extern int swap_param;

extern int cplex_solve_calls;
extern int cplex_upgrade;
extern std::string version;

#endif
