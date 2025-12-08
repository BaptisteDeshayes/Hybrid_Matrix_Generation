using namespace std;
#ifndef PRICING_H
#define PRICING_H
#include <ilcplex/cplex.h>
#include<vector>
#include "parameters.h"
#include "globalvariables.h"
#include "qinstance.h"
#include <fstream>
#include <unordered_map>

//class qinstance;

struct QuantumSolution {
    double energy;
    std::unordered_map<std::string, int> solution;
};

class pricing{

public:
	CPXENVptr env;
	CPXLPptr lp;
	double* q0;//n dimensional vector of original linear terms in the o.f.
	double** Q0;//n by n vector of original quadratic terms in the o.f.

//constructor and destructor
	pricing(CPXENVptr, qinstance*, int=1);

	~pricing();

//methods:

	void chgobj(int);
	void openblock(int);
	void closeblock(int);
	double getredcost(int);
	void solve_cplex(int);
	std::vector<QuantumSolution> solve_dwave();
	std::vector<QuantumSolution> solve_qaoa();
	void set_solution(const QuantumSolution& qsol);


	double* getx(int);

	double getsol();

	//debug methods:
	int write();
	int write(char*);

	//read the solution writted by the python file
	unordered_map<string,int> read_quantum_solution(const string& filename,int solution_number, double &energy);

	int getalert();
	int getterminate();
	int* getblockindices();
	double getbestbound();
	void setDuals_matrix(double**);
	void setduals_conv(double);
	int setcutup(double);
    int setparam_intsollim(int);

private:

	int status;
	int alert;
	int terminate;
        double solpricing;//value of solution
      	double * xoptpricing;//vector of size n to store the optimal point (as given by cplex getx)

	int n;//original problem dimension
	int mq;//number quadratic constraints
	int ml;//number lower linear costraints
	int me;//number equality linear constraints
	int m;//number rows = mq+ml+me.
	int nblocks;//number of blocks
	int dimblock;//size of blocks
	int* blockindices;//vector of size dimblock which contains the indices of the block
	double * xoptblock;//vector of size n where the fist dimblock elements are the optimal vector, the rest is 0
	double ** Duals_matrix;
	double duals_conv;
	const qinstance* pb;
	int pricingint;
	double bestbound;

};


#endif
