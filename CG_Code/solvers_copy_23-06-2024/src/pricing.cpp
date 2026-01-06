#include <iostream>
using std::cout;
using std::endl;
#include "pricing.h"
#include <math.h>
#include <sstream>
#include <unordered_map>
#include <vector>



//#include <assert.h>

#define sgn(a) ((a) >= (0) ? (1) : (-1))
#define n_els(a) (sizeof(a)/sizeof(a[0]))
void delete_vec_array(vector<double* > & vec){
	for (int i=0;i<vec.size();i++){
		delete[] vec[i];
	}
	vec.clear();
}

//Constructor
pricing::pricing(CPXENVptr _env, qinstance* _pb, int param):
					status(0), pb(_pb), pricingint(param), alert(0), bestbound(0), terminate(0), nblocks(1), solpricing(0), xoptpricing(NULL), blockindices(NULL),
					Duals_matrix(NULL), duals_conv(0) {

	env=_env;
	lp=NULL;
	n=pb->n;
	mq=pb->mq;
	ml=pb->ml;
	me=pb->me;
	m=pb->m;
	nblocks = pb->nblocks;
	xoptpricing=new double[n];
	xoptblock = new double[n];
	double * ub=new double[n];
	char* ctype=NULL;
//così di default lo lascia continuo e se lo voglio intero lo mette intero!
	int i;
	for(i=0;i<n;i++){
		xoptpricing[i]=0.;
		xoptblock[i]=0.;
		ub[i]=0.;
	}
	// create the problem:
	lp = CPXcreateprob (env, &status, "pricing");
	//check if an error occurs:
	if ( lp == NULL ) {
		fprintf (stderr, "Failed to create LP.\n");
		return;
	}

	//populate:
	if(pricingint){
		ctype= new char[n];
		for(i=0;i<n;i++){
			ctype[i]='B';
		}
	}
	status = CPXnewcols (env, lp, n, NULL, NULL,ub, ctype, NULL);//initialize with obj =0 and bounds to 0
	if (status) return;
	delete[] ctype;

//set time limit (see parameters.h)
	status = CPXsetdblparam(env, CPX_PARAM_TILIM, TIMELIMIT_PRICING);
	if(status) cerr << "failed to set time limit" << endl;
		//
	if (earlystop){
		status = CPXsetintparam(env, CPX_PARAM_INTSOLLIM, 1);//avevamo detto 1
		if(status) cerr << "failed to set max number of integer sol=1" << endl;
	}//endif earlystop

	if(populate){
		status = CPXsetintparam(env, CPXPARAM_MIP_Pool_Replace, 2);
	}

	delete[] ub;

}//end constructor

///////////////
//destructor
/////////
pricing::~pricing(){

	 if ( lp != NULL ) {
		status = CPXfreeprob (env, &lp);
		if ( status ) {
		 fprintf (stderr, "CPXfreeprob failed, error code %d.\n", status);
		}
	 }
	// delete[] q0;
	 //delete[] qnew;
	 //for (int i=0;i<n;i++){
	 //delete[] Q0[i];
	 //delete[] Qnew[i];
	// }
	// delete[] Q0;
	// delete[] Qnew;
	 //for (int i=0;i<xoptpricing.size();i++){
	//	delete[] xoptpricing[i];
	 //}
	delete[] xoptpricing;
	if (blockindices) delete[] blockindices;
	delete[] xoptblock;

}//end destructor

//////////////////
//methods:

void pricing::openblock(int l){
	int i, j;
	int status;
	dimblock= pb->sizes[l] ;
	blockindices=new int[dimblock];
	char *lu =new char[dimblock];
	double *bd= new double[dimblock];
//set xoptblock to 0:
	for(i=0;i<n;i++){
		xoptblock[i]=0.;
	}//end i
	//double *obj= new double[dimblock];
	//
	//double finalsol=0;

	//
	int count=0;
	for(i=0;i<n;i++){
		//cout << "pb->blocktable[" << l << "][" << i << "] = " << pb->blocktable[l][i] << endl;
		if(pb->blocktable[l][i]>-1){
			
			blockindices[count]=i;
			count++;
			
			
		}//endif
	}//end i

	//cout << "dimblock " << l <<" = " << dimblock << endl;
//change ub to 1
	for(i=0;i<dimblock;i++){
		
		lu[i]='U';
		bd[i]=1.;
		
			//cout << "blockindices[" << i << "] = " << blockindices[i] << endl;
		}
	status= CPXchgbds (env, lp, dimblock, blockindices, lu, bd);
//set obj function to 0
	for (i=0;i<dimblock;i++){
		for (j=0;j<=i;j++){
			status = CPXchgqpcoef(env, lp, blockindices[i], blockindices[j], 0.);
		}
	}

	delete[] bd;
	delete[] lu;

}//end openblock

void pricing::closeblock(int l){
	int i, j;
	int status;
	char *lu =new char[dimblock];
	double *bd= new double[dimblock];
//set xoptblock to 0: (only components of block:)
	for(i=0;i<dimblock;i++){
		xoptblock[i]=0.;
	}//end i
//change ub to 0
	for(i=0;i<dimblock;i++){
		lu[i]='U';
		bd[i]=0.;
	}
	status= CPXchgbds (env, lp, dimblock, blockindices, lu, bd);
//set obj function to 0
	for (i=0;i<dimblock;i++){
		for (j=0;j<=i;j++){
			status = CPXchgqpcoef(env, lp, blockindices[i], blockindices[j], 0.);
		}
	}

	delete[] blockindices;
	blockindices=NULL;
}//end closeblock

void pricing::chgobj(int l){

	int i,j;
	int status;
	for (i=0;i<dimblock;i++){
		for(j=0;j<i;j++){
			status=CPXchgqpcoef(env, lp, blockindices[i], blockindices[j], Duals_matrix[i][j]);//non diagonal
		}//endfor j
//elemnts on the diagonal (now j==i)
		status=CPXchgqpcoef(env, lp, blockindices[i], blockindices[i], 2.*Duals_matrix[i][i]);//diagonal
	}//endfor i
	if(status){
		fprintf (stderr, "Failed to chgQPcost in pricing chgobj.\n");
	}

}//end chgobj


//////////////
double pricing::getredcost(int l){//ha senso che sia qui dentro.
	double cost= solpricing- duals_conv;//giusto! Ora ho sottratto il termine noto pi0, quindi è proprio il costo ridotto!
	return cost;
}

/////////////////
// --- Résolution via CPLEX ---
void pricing::solve_cplex(int l) {
	terminate=0;
	if (populate || earlystop){
		status=setcutup(duals_conv);
		if(status) cerr << "failed to set cut up" << endl;
	}//endif populate

	if(!pricingint){
		status = CPXsetintparam(env, CPXPARAM_OptimalityTarget, 3);
		status = CPXsetintparam(env, CPX_PARAM_QTOLININD, 1);//on these coefficients pay attention
	}
	status = CPXmipopt(env, lp);
	//debug
	//cout << CPXgetstat(env,lp) << endl;
	if ( status ) {
		fprintf (stderr, "Failed to optimize pricing problem. Error= %d\n",status);
	}

	status = CPXgetstat(env, lp);
	if (status==103){//that is, infeasible
//		cout << "block number : " << l << " ";
//		cout << "optimality condition!" << endl;
		terminate=1;
	}
	if (earlystop){
		if (status==107||status==108){
			cout << "timelimit reached (pricing), instance: " << pb->name << endl;
			status=CPXgetbestobjval(env, lp, &bestbound);
			if (status) cerr << "failed to set bestbound" <<endl;
			alert=1;
		}
	}//endif earlystop
	else{//else= if not earlystop
		if (status==108){
			cout << "timelimit reached (pricing), instance: " << pb->name << endl;
			status=CPXgetbestobjval(env, lp, &bestbound);
			if (status) cerr << "failed to set bestbound" <<endl;
			alert=1;
		}
	}//endelse_earlystop

//if feasible:
	if (!terminate){
//now it solved and it is time ti get the solution pool.
		if(populate){
			status = CPXpopulate (env, lp);
		if(status) cerr << "failed to call populate" << endl;
		}//endif populate

//update xopt and sol:
//if not feasible I do NOT update them!
//so getredcost do not change, because both solpricing and duals of master do not change.
// hence, redcost remains <0 and I have to add another flag (given by terminate!=0) to interrupt the cycle.
//store them in structures which will be copied into other ones if needed. They simply contain 
//the values after the current optimization.

//optvalue
		status=CPXgetobjval(env, lp, &solpricing);
		if(status) cout << "failed getsol pricing" << endl;
//opt vector
		status= CPXgetx(env, lp, xoptpricing, 0, CPXgetnumcols(env, lp)-1);
		if (status){
			cout << "type of problem solution: " << CPXgetstat(env, lp) << endl;
			cout << "Error in getx_ pricing. Status = " << status << endl;
		}

		for(int i=0;i<dimblock;i++){
			xoptblock[i]=xoptpricing[blockindices[i]];
		}//endfor i

	}//endif_notterminate=> call populate, store opt val and vector
	 return;

}//end solve

// --- Résolution via Python / Quantum Solver ---

std::vector<QuantumSolution> pricing::solve_dwave() {
    terminate = 0;
    std::vector<QuantumSolution> solutions;

    // Export du LP
    std::string filename = "pricing_problem_" + version + ".lp";

	int status = CPXwriteprob(env, lp, filename.c_str(), "LP");
    if (status) {
        cerr << "Erreur export LP" << endl;
        terminate = 1;
        return solutions;
    }

    // Appel du script Python
   	//std::string cmd ="~/env/qantumenv/bin/python3.12 src/quantum_Dwaves.py " + version; //Local
	std::string cmd= "/home/dist/deshayes/miniconda3/envs/qaoa_env/bin/python3 src/quantum_Dwaves.py " + version; //Magi
	system(cmd.c_str());
    int solution_number = 1;

    while (true) {
        double energy = 0.0;

        // ⬇ récupère la solution SANS l’énergie
		std::string filename_sol = "quantum_solution_" + version + ".txt";
        auto solmap = read_quantum_solution(filename_sol, solution_number, energy);

        //cout << "energy_solvedwave :" << energy << endl;

        if (solmap.empty()) {
            //cout << "vide" << endl;
            break;
        }

        // ⬇ créer la structure
        QuantumSolution qs;
        qs.energy = energy;
        qs.solution = solmap;

        // ⬇ l’ajouter au tableau
        solutions.push_back(qs);

        solution_number++;
    }

    if (solutions.empty()) {
        cerr << "Aucune solution lue depuis quantum_solution.txt" << endl;
        terminate = 1;
    }

    return solutions;
}




std::vector<QuantumSolution> pricing::solve_qaoa() {

    terminate = 0;
    std::vector<QuantumSolution> solutions;

	std::string filename = "pricing_problem_" + version + ".lp";

	int status = CPXwriteprob(env, lp, filename.c_str(), "LP");
    if (status) {
        cerr << "Erreur export LP" << endl;
        terminate = 1;
        return solutions;
    }

    // Appel du script Python
	//std::string cmd ="~/env/qantumenv/bin/python3.12 src/qaoa.py " + version; //local
	std::string cmd = "/home/dist/deshayes/miniconda3/envs/qaoa_env/bin/python3 src/qaoa.py " + version; //Magi
	

    system(cmd.c_str());
	

    int solution_number = 1;

    while (true) {
        double energy = 0.0;

        // ⬇ récupère la solution SANS l’énergie
		std::string filename_sol = "quantum_solution_" + version + ".txt";
        auto solmap = read_quantum_solution(filename_sol, solution_number, energy);
		

        //cout << "energy_qaoa :" << energy << endl;

        if (solmap.empty()) {
            //cout << "vide" << endl;
            break;
        }

        // ⬇ créer la structure
        QuantumSolution qs;
        qs.energy = energy;
        qs.solution = solmap;

        // ⬇ l’ajouter au tableau
        solutions.push_back(qs);

        solution_number++;
    }

    if (solutions.empty()) {
        cerr << "Aucune solution lue depuis quantum_solution.txt" << endl;
        terminate = 1;
    }

    return solutions;
}


void pricing::set_solution(const QuantumSolution& qsol) {

    // Export du LP
    status = CPXwriteprob(env, lp, "pricing_problem.lp", "LP");
    if (status) {
        cerr << "Erreur export LP" << endl;
        terminate = 1;
        return;
    }

    // --- 1) Vérification ---
    if (qsol.solution.empty()) {
        cerr << "Aucune solution transmise à set_solution()" << endl;
        terminate = 1;
        return;
    }

    // --- 2) Stockage de l'énergie ---
    solpricing = qsol.energy;
    // (ou qsol.energy si c'est bien le champ de la structure)

    // --- 3) Mise à zéro de toutes les variables ---
    int nbVars = CPXgetnumcols(env, lp);
    for (int i = 0; i < nbVars; i++) {
        xoptpricing[i] = 0.0;
    }

    // --- 4) Remplir la solution depuis qsol.solution ---
    for (const auto &kv : qsol.solution) {
        const string &var = kv.first;
        int value = kv.second;

        if (!var.empty() && var[0] == 'x') {
            int idx = stoi(var.substr(1)) - 1;   // "x14" → 13
            if (idx >= 0 && idx < nbVars) {
                xoptpricing[idx] = (double)value;
            }
        }
    }

    // --- 5) Mettre à jour le bloc local ---
    for (int i = 0; i < dimblock; i++) {
        xoptblock[i] = xoptpricing[blockindices[i]];
    }
}



unordered_map<string,int> pricing::read_quantum_solution(const string& filename, int solution_number, double &energy){
    //cout << filename << endl ;
	ifstream infile(filename);
    unordered_map<string,int> solution;
    energy = 0.0;

    if (!infile.is_open()) {
        cerr << "Error opening file: " << filename << endl;
        return solution; // map vide
    }

    string line;
    int currentSolutionNumber = 0;

    while (getline(infile, line)) {
        if (line.empty()) continue;

        if (line.rfind("Solution", 0) == 0) {
            currentSolutionNumber++;
            if (currentSolutionNumber > solution_number) break;
            if (currentSolutionNumber < solution_number) solution.clear();
            continue;
        }

        string var;
        double val;
        stringstream ss(line);
        if (!(ss >> var >> val)) continue;

        if (var == "energy" && currentSolutionNumber == solution_number) {	
            energy = val;
        } else if (currentSolutionNumber == solution_number) {
            solution[var] = static_cast<int>(val);
        }
    }
	
    return solution; // vide si pas trouvée
}



//getx
double* pricing::getx(int l){
	return xoptblock;
}//end getx

/////
//getsol
double pricing::getsol(){
	return solpricing;
}//end getsol

///////////////////
int pricing::write(){
	string s1= "pricing_";
	string s2=pb->name;
	string s3= s1+s2;
	return CPXwriteprob(env,lp, s3.c_str(), NULL);
}//end write

///////////////////
int pricing::write(char* newname){
	return CPXwriteprob(env,lp, newname, NULL);
}//end write

int pricing::setcutup(double duals_conv){
        double cutup=duals_conv- (1+abs(duals_conv))*1e-6;
        return CPXsetdblparam(env, CPX_PARAM_CUTUP, cutup);
}//end setcutup

int pricing::setparam_intsollim(int param){
    int status;
    status = CPXsetintparam(env, CPX_PARAM_INTSOLLIM, param);
    if(status) cerr << "failed to change max number of integer sol pricing" << endl;
    return status;
}//end setparam_intsollim


int pricing::getalert(){
	 return alert;
}//end getalert

void pricing::setduals_conv(double _duals_conv){
	duals_conv=_duals_conv;
}
void pricing::setDuals_matrix(double ** _Duals_matrix){
	Duals_matrix=_Duals_matrix;
}

int pricing::getterminate(){
	 return terminate;
}//end getterminate


double pricing::getbestbound(){
	 return bestbound;
}//end getbestbound

int* pricing::getblockindices(){
	 return blockindices;
}//end getbestbound



//////////////////
//end of file
