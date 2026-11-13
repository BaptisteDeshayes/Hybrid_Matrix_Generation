using namespace std;
#include <iostream>

#include <vector>
#include <fstream>
#include "globalvariables.h"
#include "parameters.h"
master *ms;
pricing *sub;
// vector <double> x0;
// vector <double> xk;
char add_qc;
char *output_name;
int maxit;
double tol;
double BIGM;
double BIGM_perc;
vector<double> xopt_BB;
vector<double> xopt;
double sol;
double cputime;
int prob = 0;
int unbounded = 0;
int k;
int dimlast;
int nodesBBSD = 0, n_pruned_infeas = 0, n_pruned_bound = 0, n_pruned_opt = 0, nodesCplex = 0, nodesBBSDint = 0, nodesCplexint = 0, nadjust = 0, nleft = 0, nright = 0;
int pricingint;
clock_t iBBSDstart, iBBSDopt, CRtimestart, CRtimestop, branchleftstart, branchleftstop, branchrightstart, branchrightstop;
clock_t adjuststart, adjuststop, timelimBBstart, timelimBBstop;
ofstream timnod;
double iBBSDoptdur, CRtime, branchlefttime, branchrighttime, adjusttime, timeRestart = 0.;
double tolerance = 1e-6;
// double * newcost;
double *gradf = NULL;
// bool cuts = false;
double obj_mas;
double timelim;
int timelim_reached = 0;
int par_right_cols;
int par_gradientcuts;
int cplex_solve_calls = 0;
int cplex_upgrade = 0;

char *out_path;
int par_write = 0;

vector<double> currentsol, currenttime;
// #endif

double UB = 1e75;
double LB = -1e75;
// double dualbound = -1e75;

double time_master = 0.0;
double time_setup_master = 0.0;
double time_restart_master = 0.0;
double time_total_master = 0.0;
double time_total_pricing = 0.0;
double time_starting = 0.0;
double time_clean_master = 0.0;
double time_pricing = 0.0;
double time_adding_grad_cuts = 0.0;

int earlystop = 0;
int populate = 0;
int addallcols = 0;
int masterdel = 0;
int onecol = 0;
int swap_param = 0;

std::string version = "unknown";

ofstream output;
