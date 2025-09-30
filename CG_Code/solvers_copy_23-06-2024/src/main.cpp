/*
ok bigm come frazione della somma di tutti i coefficienti, frazione letta in ingressso
manca riscrittura del problema coi vincoli quadratici (devono esser già presenti nel file originale e non scrive nessun file)
manca gestione bigm negativo in modo migliore, scrivere newrows e poi aggiungere addcols solo quando ci sono le y.

*/
//include the libraries and the header files
#include <iostream>
#include <cmath>
#include <string>
#include <fstream>
#include <stdlib.h>
#include <vector>
using namespace std;
#include <time.h>

#include "master.h"
#include "pricing.h"
#include "parameters.h"
#include "qinstance.h"

//include global variables
#include "globalvariables.h"

//start main.
int main(int argc, char** argv) {
	//ARGV list:
	//0: executable
	//1: source filename
	//2: block_file name
	//3: output filename
	//4: parameter for integer pricing (1= integer 0 = continuous)
	//5: percentage_BIGM: fraction of the bigm to be used
	//6: parameter for earlystopping the pricing (1= early stop, 0 = no early stop)
	//7: populate pricing (and provide master) with several columns (1 = yes, 0 = no = default)
	//8: max dim to generate all the possible columns in the pricing (default =0)
	//9: strategy to delete columns master: 0 = no deletion, 1 = every 5 its, 20% of those with positive red cost; 2= every 10 its, 60%
	//10: adding all columns or only one with negative red cost. 0 = all, 1 = only one.

	char* input_name;
	char* blockfile;
	char* output_name;
	int par_pricing;
        int kframe;
        int seed;
        par_write=0;

        if (argc >= 14) {
		input_name  = argv[1];
		blockfile  = argv[2];
		output_name = argv[3];
		par_pricing= atoi(argv[4]);
		BIGM_perc=atof(argv[5]);
		earlystop=atoi(argv[6]);
		populate = atoi(argv[7]);//1 = use populate function, 0 = add at most one column per block
		addallcols = atoi(argv[8]);//generate and add all columns up to dimension = addallcols;
		masterdel = atoi(argv[9]); //strategy to clean master: 0 (nothing), 1 or 2 (see above)
		onecol = atoi(argv[10]); // if not 0, add only one column per iteration (only one block considered)
                swap_param = atoi(argv[11]); // if not 0, adds also some columns with a percentage of swapped entries
                kframe=atoi(argv[12]);//size of the frame of the blocks
                seed =atoi(argv[13]);
                if (argc==15){
                    out_path=argv[14];
                    par_write=1;
                }
	}
	else {
                printf("ERROR INPUT: \n lp_name \t block_name \t out_name \t par_pricing \t perc_bigm \t earlystop \t (populate \t addallcols \t masterdel \t onecol \t swap \t kframe \t seed)\n");
		exit(2);
	}
	
	ofstream writer(output_name);
        qinstance pb(input_name, blockfile, kframe, seed);
	maxit = MAXITER;
	tol = TOL_GLOB;
	timelim = TIMELIMIT;

	 // --- écrire l'entête CSV ---
    writer << "output_name;par_pricing;BIGM_perc;earlystop;populate;addallcols;"
           << "masterdel;onecol;swap_param;kframe;seed;pb_density;"
           << "sol;k;dimlast;cputime;time_master;time_total_master;"
           << "time_pricing;time_total_pricing"
           << endl;

	//BIGM = 0;
	int n = pb.n;
	pb.solve(par_pricing);
        writer << output_name << ";" << par_pricing << ";" << BIGM_perc << ";"
               << earlystop << ";" << populate << ";" << addallcols << ";"
               << masterdel << ";" << onecol << ";" << swap_param << ";";
        writer << kframe << ";" << seed << ";" << pb.density << ";";
	writer << sol << ";" << k << ";" << dimlast << ";" << cputime
	<< ";" << time_master << ";" << time_total_master
	<< ";" << time_pricing << ";" << time_total_pricing
	 << endl;
	for(int i=0;i<n;i++){
                //cout << "xopt [" << i <<"] = " << xopt[i] << endl;
	}
	writer.close();
	cout << "sol = " << sol << endl ;
	return 0;
}//end main.


//debug/////////////////////////////////   DEBUG        ///////////////////////////////////////////
//debug/////////////////////////////////   DEBUG        ///////////////////////////////////////////
//debug/////////////////////////////////   DEBUG        ///////////////////////////////////////////
/*
	CPXENVptr env;
	CPXLPptr lp;
	int status;
	int i,j,l;
// Create Cplex environment:
	env = CPXopenCPLEX(&status);

//check if an error occurs:
	if ( env == NULL ) {
		char  errmsg[CPXMESSAGEBUFSIZE];
		fprintf (stderr, "Could not open CPLEX environment.\n");
		CPXgeterrorstring (env, status, errmsg);
		fprintf (stderr, "%s", errmsg);
	}
	int n = pb.n;
	ms = new master(env,&pb);
	char name[] = "master.lp";
	cout << ms->write(name) << endl;
	int nb = ms->getnumblocks();
	cout << "nb = " << nb << endl;
	for(l=0;l<nb;l++){
	cout << ms->getsizeblock(l) << endl;
		ms->addallxp(l);
	}//end allpoints

	char name2[] = "masterafter.lp";
	cout << ms->write(name2) << endl;
	ms->solve();
	cout << ms->getsol() << endl;
	xopt = ms-> getx();
	for(i=0;i<n;i++){
		cout << "xopt [" << i <<"] = " << xopt[i] << endl;
	}
	delete ms;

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
*/
//end_debug
//debug/////////////////////////////////  END DEBUG        ///////////////////////////////////////////
//debug/////////////////////////////////  END DEBUG        ///////////////////////////////////////////
//debug/////////////////////////////////  END DEBUG        ///////////////////////////////////////////



//end main
