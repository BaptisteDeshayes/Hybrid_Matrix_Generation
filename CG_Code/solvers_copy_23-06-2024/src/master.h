using namespace std;
#ifndef MASTERPROGRAM_H
#define MASTERPROGRAM_H

#include<vector>
#include <ilcplex/cplex.h>
#include <fstream>
#include <assert.h>
#include "qinstance.h"

//class qinstance;

class master{

public:
	//vector<double> costs;//current vector of costs.
	//vector<double> y;//slack variables for the equality constraints. The first component is for the simplex constraint.
	vector<double> M;//Big Ms for the constraints. The last one is for the simplex constraint.
	//vector<vector<double> > Aip;//coefficients for the 'quadratic' constraints
	//vector<vector<double> > Bip;//coefficients for the lower equal constraints
	//vector<vector<double> > Cip;//coefficients for the equality constraints (except for the simplex constraint)
	CPXENVptr env;
	CPXLPptr lp;
	int status;
//constructor and destructor
  master(CPXENVptr, const qinstance *);// pb

  virtual ~master();

//methods:
	//void addcol(const vector <double*> &, const vector <int> &);
	void addcol(double*, int);
	void addallxp(int);
	double* getduals();
	double** getdualsmatrix(int);
	double getdualsconv(int);
	vector<double> getredcost();
        //void removeyzeros(double perc);//!!!
        void removemuzeros(double perc, int N);//!!!
	void removeallzeros();
	void solve();
	vector <double> getx();
	double getsol();
	int getdim();//the actual dim, given by 'mu' variables, not artificial ys.
	int getdimy();
	int getnumblocks();
	int getsizeblock(int);
//debug methods:
	int write();
	int write(char*);

protected:

	int n;//original problem dimension
	int mq;//number quadratic constraints
	int ml;//number lower linear costraints
	int me;//number equality linear constraints
	int m;//number rows = mq+ml+me.
	int nblocks;//number of blocks
	int dimmu;//current dimension of the simplex
	int *dimmubl;//columns for block: total, no updated while remove: useful for names
	int dimX;
	int dimY;
	int dimy;
	double* duals;//dual variables
	double *** Duals_matrix;//dual variables of convex combinations in matrix form. For each block l, each i and j
	double * duals_conv;//only the pi0 dual variables, size of nblocks.
        vector <double> rcmaster;//reduced costs
        vector <int> rchistory;
	vector <double> xmaster;
	double solmaster;//solution.
	// variable names
	char** muname;
	char* Ynames;
	char* Xnames;
	char* rownames;
	char** ynames;

	const qinstance * pb;
	int ninitialcols;//number of cols after the construction: X, y, Y. The other cols are the mu.
	//dictionaries for variables X, Y_l, also for mu?
	int ** DcolsX;
	int *** DcolsY;

	//dictionaries for constraints: Ai, Y=X, Y=mu, Convexity

	int *** Drowsconvcomb;//[l][i][j]
	int * Drowsconvexity;//[l].
};//end base class
//



#endif

