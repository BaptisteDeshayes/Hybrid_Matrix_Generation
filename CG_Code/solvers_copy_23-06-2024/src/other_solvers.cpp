//using namespace std;

#include <iostream>
using std::cout;
using std::endl;
#include <ilcplex/cplex.h>
#include <vector>
#include <time.h>
#include <fstream>
#include "solvers.h"
#include "parameters.h"
#include "globalvariables.h"
#include "qinstance.h"


#include "globalvariables.h"

void solveqpCplex(qinstance * pb, int p, int qtolin, int CR){

/*
Solves (with Cplex) the following problem:
Minimize: x^T sigma x + l^T x
Subject to
Ax >= b
Cx = d
bounds:
lb <= x <= ub

*/

	clock_t  cplex_start, cplex_stop;
	double	duration;
	CPXENVptr env=NULL;
	CPXLPptr lp =NULL;
	int	status = 0;
	prob =0;
//cout << prob << endl;
	int	n=pb->n;
	double sum=0;
	int i, j, h;
	double* w=new double[n];
#ifdef OUTPUT
	//write in the output:
	//namefile
	output << pb->name << "_qtolin:"<< qtolin<< ";";
	//input data:
	output << timelim << ";" << maxit<< ";" << p << ";" << 9 << ";" << 9 << ";" ;//abuso: invece che scrivere sempre 1 solo per differenziarlo da 0, metto il valore del qpmethod, che tanto si capisce tutto lo stesso!
//	output << timelimit << ";" << maxiter << ";" << 0 << ";" << par_master << ";" << par_pricing << ";";
#endif
// Create Cplex environment:

	env = CPXopenCPLEX(&status);

//check if an error occurs:

	if ( env == NULL ) {
		char  errmsg[CPXMESSAGEBUFSIZE];
		fprintf (stderr, "Could not open CPLEX environment.\n");
		CPXgeterrorstring (env, status, errmsg);
		fprintf (stderr, "%s", errmsg);
		goto TERMINATE;
	}

status = CPXsetintparam(env, CPX_PARAM_THREADS, 1);

status = CPXsetintparam(env, CPX_PARAM_QTOLININD, qtolin);
//status = CPXsetintparam(env, CPX_PARAM_PREIND, qtolin);

if(TEST_CONVERGENCES){
	status = CPXsetdblparam(env, CPX_PARAM_TILIM, timelim);
}
else
	status = CPXsetdblparam(env, CPX_PARAM_TILIM, TIMELIMIT);

// create the problem:
	lp = CPXcreateprob (env, &status, "cplex");
//check if an error occurs:
	if ( lp == NULL ) {
		fprintf (stderr, "Failed to create LP.\n");
		goto TERMINATE;
	}

//populate

	status = CPXreadcopyprob(env,lp, pb->name, NULL);
	if ( status ) {
		fprintf (stderr, "Failed to read the problem in the Cplex solver.\n");
		goto TERMINATE;
	}

//copy the current quadratic matrix:
	for (int i=0;i<n;i++){
		for(int j=i;j<n;j++){
			status = CPXchgqpcoef(env, lp, i, j, pb->Q[i][j]);
			if (status){
				cout << "error in reading the Q matrix" << endl;
				goto TERMINATE;
			}
		}//endfor
	}//endfor


//check if the problem type is correct:
	if (CPXgetprobtype (env, lp) != pb->probtype){
		status = CPXchgprobtype (env, lp, pb->probtype);//crea il vettore ctype ma di var continue. Vanno messe b credo!
		if (status){
			cout << "failed to set the problem type in othersolvers. Probtype = " << pb->probtype << endl;
			goto TERMINATE;
		}
		int* indices = new int[n];
		for (int i=0;i<n;i++){
			indices[i]=i;
		}
		if (pb->vartype){
			status = CPXchgctype (env, lp, n, indices, pb->vartype);
		}
		else {//in this case the problem can only be continuous
			char* values= new char[n];
			for (int i=0;i<n;i++)
				values[i]='C';
			status = CPXchgctype (env, lp, n, indices, values);
			delete[] values;
		}
		delete[] indices;
	}

//optimize:

	if (p==5){
		status = CPXsetintparam (env, CPX_PARAM_SIFTALG, 1);
		if ( status ) {
			fprintf (stderr, "Failed to choose the QP method_1, error %d.\n", status);
		}
	}
   //Choose algorithm for solving the QP or the initial QP in the BnB:

	if (CR || pb->probtype == 5) 
		status = CPXsetintparam (env, CPXPARAM_QPMethod, p);
	else
		status = CPXsetintparam (env, CPXPARAM_MIP_Strategy_StartAlgorithm, p);
	if ( status ) {
		fprintf (stderr, "Failed to choose the QP method, error %d.\n", status);
	}


//CONT relaxation
	if (CR){
		//pb->probtype =5;
		status = CPXchgprobtype (env, lp, CPXPROB_QP);
		if (status){
			cout << "failed to get the CR of the problem" << endl;
			goto TERMINATE;
		}
	}//endif_CR
//SOLVE:
	cplex_start = clock();
	if (CR || pb->probtype == 5) 
		status = CPXqpopt (env, lp); 
	else status = CPXmipopt (env, lp);
	cplex_stop = clock();
	prob = status;
	if ( status ) {
		cout << "Failed to optimize QP (Cplex)." ;
		cout << endl << status << endl;
		//prob=CPXgetstat(env, lp);
		goto TERMINATE;
	}

//write sol:

	status=CPXgetobjval(env, lp, &sol);
	cout << "sol= " << sol << endl;
	status= CPXgetx(env, lp, w, 0, CPXgetnumcols(env, lp)-1);
	for(i=0;i<n;i++){
		xopt[i]=w[i];
	}//endfor

//write problem
//status = CPXwriteprob (env, lp, "provo.lp", NULL);

	if(CR==0 && pb->probtype ==7){
		nodesCplex = CPXgetnodecnt(env, lp);
		nodesCplexint = CPXgetnodeint(env, lp);
	}

	delete[] w;

TERMINATE:

//free the problem object

	if ( lp != NULL ) {
		status = CPXfreeprob (env, &lp);
		if ( status ) {
			fprintf (stderr, "CPXfreeprob failed, error code %d.\n", status);
		}
	}

//close the CPLEX environment

	if ( env != NULL ) {
		status = CPXcloseCPLEX (&env);
		if ( status ) {
			char  errmsg[CPXMESSAGEBUFSIZE];
			fprintf (stderr, "Could not close CPLEX environment.\n");
			CPXgeterrorstring (env, status, errmsg);
			fprintf (stderr, "%s", errmsg);
		}
	}

/////////////////////////////////////////////////////////////////////////////////////////

	//cplex_stop = clock() ;
	duration = ( 1.0 * (cplex_stop - cplex_start) ) / CLOCKS_PER_SEC ;
	cputime=duration;
#ifdef OUTPUT
	output<< duration << ";" << 0 << ";" << 0 << ";" << 0 << ";" << 0 << ";" << 0 << ";" << 0 << ";" << 0 << ";" << 0 << ";" << 0 << ";" << sol << ";" << prob << ";" << 0 << ";" << 0 << endl;
#endif

	//if (CR) pb->reset();


}//end solveqpCplex





