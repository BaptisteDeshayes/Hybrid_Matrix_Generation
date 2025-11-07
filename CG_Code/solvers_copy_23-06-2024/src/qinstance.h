using namespace std;
#ifndef QINSTANCE_H
#define QINSTANCE_H
#include <vector>
#include <string.h>
#include "solverstats.h"

class qinstance{

public:
//constructor and destructor
        qinstance(char*, char*, int, int);//with block structure
	qinstance();
	//qinstance(const qinstance &);
	~qinstance();

//methods:
	//void solve(int par_alg, int par_master, int par_pricing, int =0);
	//void solveCplex(int,int, int =0);
	SolverStats solve(int =1);
	void rewrite_qconstrs(const char*, char='A');
	//void set_cont_relax();//makes the problem continuous
	//void increase_diag(double eps);
	//void set_integer();//makes all the variables integer
	//void set_binary();//makes the problem binary, by setting all the variables binary.
        //void rewrite_pb(char*);//rewrites the problem in lp format with the modifications
	//void reset();
//fields:
        double density;// density of the instance.
	int n;//number columns
	int mq;//number quadratic constraints
	int ml;//number lower linear costraints
	int me;//number equality linear constraints
	int m;//number rows = mq+ml+me. All the constraints.
	//int neq;//number of equality constraints
	//int ngeq;// number of inequalities (">=") constraints
	//int nlb;//number of lower bounds
	//int nub;//number of upper bounds
//blocks:
	int nblocks;//num blocks
        vector <int> sizes;//vector of sizes of the k blocks.
        vector < vector <int> > blocktable;//array of size k*n whith the specfied element in each block
        int kframe;
//objective function:
	double **Q0;
	double* qlin;//linear part.

//quadratic constraints:
	int* qclinnzcount;
	int* qcqnzcount;
	double* qcrhs;
	char* qcsense;
	int** qclinind;
	double** qclinval;
	int* qclinspace;
	int* qclinsurplus;
	int** qcquadrow;
	int** qcquadcol;
	double** qcquadval;
	int* qcquadspace;
	int* qcquadsurplus;

//linear constraints:
//lower
	int* rnzcnt_l;
	int** rmatbeg_l;
	int** rmatind_l;
	double** rmatval_l;
	int rmatspace_l;
	int rsurplus_l;
	double* rhs_l;
	char* sense_l;
//equality
	int* rnzcnt_e;
	int** rmatbeg_e;
	int** rmatind_e;
	double** rmatval_e;
	int rmatspace_e;
	int rsurplus_e;
	double* rhs_e;
	char* sense_e;
	// int rnzcount_l;// number of nonzeros in the lower linear constraints
	// int* rmatbeg_l;
	// int* rmatcnt_l;
	// int* rmatind_l;
	// double* rmatval_l;
	// int rmatspace_l;
	// int rsurplus_l;
	// char* sense_l;//for master!!
	// double* rhs_l;

	// int rnzcount_e;// number of nonzeros in the lower linear constraints
	// int* rmatbeg_e;
	// int* rmatcnt_e;
	// int* rmatind_e;
	// double* rmatval_e;
	// int rmatspace_e;
	// int rsurplus_e;
	// char* sense_e;
	// double* rhs_e;

//feasible initial point:
	double* initial_point;





//bounds
	double* lb;
	double* ub;
	char * name;//name of the instance
	int probtype;//type of problem: MIQP, QP...
	char *vartype;//specifies which variables are integer for MIQPs
	int integersol;//vabeh

	//vector <double> xopt_BB;//optimal vector_BB
	//vector <double> xopt;//optimal vector (for the CR)
	//double sol;//optimal value
	//double time;//time for the solution

	//int surplus_Q;//surplus for the quadratic part in the o.f.
	//int surplus_C;//surplus for the constraints




	
private:


};


#endif
