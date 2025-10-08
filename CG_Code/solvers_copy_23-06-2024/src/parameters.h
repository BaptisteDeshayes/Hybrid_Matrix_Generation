//list of parameters and options

#define TOL_GLOB 1e-7 				//the tolerance for the DW cycle. Va bene che sia minore dell'epsilon che ho messo nel cutup!
#define MAXITER 100000				//fixed maximum number of SD iterations
//aumentarlo un po? Che arrivi anche a 50000, tanto che problema c'è?
#define TIMELIMIT 3600				//fixed maximum timelimit; i changed to 1h but before it was 10h
#define TIMELIMIT_PRICING 10800			//fixed timelimit for the pricing program
#define TOL_REMOVE_EXTR_POINTS 1e-11		//tolerance for the "column dropping rule"
#define TOL_REDCOSTS 1e-3                       //tolercance to count the vars with +ve red cost to eliminate
#define TEST_TOL false				//parameter to be set true for testing the tolerance of FGPM.
#define TEST_CONVERGENCES false			//parameter to be set true for testing the "rate of convergence" of SD w.r.t. Cplex.

#define tol_acdm_solve_norm	1e-10		//tolerance for an optimality certificate in ACDM

#define INTEGER
//#define BBOUTPUT

//parameters for the FGPM algorithm
#define GAMMA 1.0e-04

#define iprint_fgpm	0;

#define maxits_fgpm	500000

#define max_fc_fgpm	5000000

#define lmax  1.0e+30
#define lmin  1.0e-30
//#define BIGM     100000

//parameter for the early stopping:
//the chosen value is a percentage of gradf(x_0)^T x_0.
#define cutoff_eps 1.0

//#define OUTPUT
