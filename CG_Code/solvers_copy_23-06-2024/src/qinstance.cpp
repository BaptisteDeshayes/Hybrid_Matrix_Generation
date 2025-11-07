#include <iostream>
#include <stdlib.h>
using std::cout;
using std::endl;
#include "solvers.h"
#include "qinstance.h"
#include <math.h>
#include <ilcplex/cplex.h>
#include <string>
#include <sstream>
#include "parameters.h"
#include "globalvariables.h"
//#include "BB.h"





//Constructors
qinstance::qinstance(char* sourcename, char* blockdataname, int _kframe, int seed):
        name(sourcename), vartype(NULL), integersol(1), kframe(_kframe),
	Q0(NULL), qlin(NULL),
	rmatbeg_l(NULL), rmatind_l(NULL),rmatval_l(NULL),
	sense_l(NULL), rhs_l(NULL),
	rmatbeg_e(NULL), rmatind_e(NULL),rmatval_e(NULL),
	sense_e(NULL), rhs_e(NULL),
	lb(NULL), ub(NULL),
	qclinnzcount(NULL),
	qcqnzcount(NULL),
	qcrhs(NULL),
	qcsense(NULL),
	qclinind(NULL),
	qclinval(NULL),
	qclinspace(NULL),
	qclinsurplus(NULL),
	qcquadrow(NULL),
	qcquadcol(NULL),
	qcquadval(NULL),
	qcquadspace(NULL),
	qcquadsurplus(NULL),
	initial_point(NULL)
	 {
	CPXENVptr env=NULL;
	CPXLPptr lp = NULL;
//
	double coef=0.;
        double min, max, val3;
	int status = 0;
	int i, j, h, l;
	char* sense=NULL;
	double* rhs=NULL;
	int rnzcount=0;
	int* r_low_ind=NULL;
	int* r_eq_ind=NULL;
	int cnt_l=0;
	int cnt_e=0;
//feasiblesolution:
	int* varindices=NULL;
	double* objvalues=NULL;
//blocks
	int compo=0;
        vector < vector <int> > index_per_block;
        int it=0;
        int * sortedcols=NULL;//columns sorted by block index
        int block_ind=0;
        int block_ind0=0;
        int ** QQ;
        density=0.;
        //int availablecols;
        //int * mergelist=NULL;
        //int mergelistsize;
	ifstream readblock(blockdataname);
        //vector < double> v;//temp vector for the constraints
//names
        string outname=name;
        string outpath=out_path;
        ostringstream ss;
        size_t found;
//char const * namevars;
//int indicedellavar;


//Reads the file with Cplex and stores the data.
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
// create the problem:
	lp = CPXcreateprob (env, &status, "cplex");
//check if an error occurs:
	if ( lp == NULL ) {
		fprintf (stderr, "Failed to create LP.\n");
		goto TERMINATE;
	}
//populate
	status = CPXreadcopyprob(env,lp, name, NULL);
	if ( status ) {
		fprintf (stderr, "Failed to read the source file.\n");
		goto TERMINATE;
	}

//////////////////////
//READ ALL THE DATA from this problem:
/////////////////////////////////////////////////

	n = CPXgetnumcols(env, lp);
//get problem type:
	probtype = CPXgetprobtype(env, lp);
	if (probtype == 7 || probtype == 8 ||probtype == 11 ){
		vartype = new char[n];
		status = CPXgetctype(env, lp, vartype, 0, n-1);
	}//endif

/////////////////////////////////////////////////
///
/// calculate density.

        density=0;
        for (int ii=0;ii<n;ii++){
            for (int jj=ii;jj<n;jj++){
                status = CPXgetqpcoef (env, lp, ii, jj, &val3);
                if (val3) density++;
                else {
                    status = CPXgetqpcoef (env, lp, jj, ii, &val3);
                    if (val3) density++;
                }
            }
        }
        density/=(n*(n+1)/2);
        cout << "the density is: " << density << endl;
/////////////////////////////////////////////////

//read structure of blocks:

	compo=0;
	readblock >> nblocks;

//cout << nblocks << endl;
        index_per_block.resize(nblocks);
        for (i = 0 ; i < nblocks ; i ++){
            index_per_block[i].resize(n);//here n is just to be on the safe side
            //the correct size of ind_per_bl[i] is sizes[i], but after this will increase.
        }
        blocktable.resize(nblocks);
	for(l=0;l<nblocks;l++){
                blocktable[l].resize(n);
		for(i=0;i<n;i++){
			blocktable[l][i]=-1;
		}
	}
        sizes.resize(nblocks);
	for (l=0;l<nblocks;l++){
		readblock >> sizes[l];
		//cout << "size of block " << l << " = " << sizes[l] << endl;
		for(i=0;i<sizes[l];i++){
			readblock >> compo;
                        index_per_block[l][i]=compo;
			blocktable[l][compo]=i;
		}
	}

	readblock.close();

/////////////////////////////////////////////////
/////////////////////////////////////////////////
/////////////////////////////////////////////////

/*
 *
 * here put the update of the blocks and of obj function
 *
 * */


        srand(seed);

        sortedcols=new int[n];
        //list all the columns sorted by block: (valid only if blocks are separate!)
        it=0;
        for(i=0;i<nblocks;i++){
            for(j=0;j<sizes[i];j++){
                sortedcols[it]=index_per_block[i][j];
                it++;
            }
        }
        //debug
        cout << "now, 'it' should be equal to n. True? it = " << it << " and n = " << n << endl;
        cout << "sizes of the blocks:" << endl;
        density =0;
        for (int ii=0;ii<nblocks;ii++){
            //cout << " block " << ii << " has size " << sizes[ii] << endl;
            density+=sizes[ii]*(sizes[ii]+1)/2;
        }
        density/=(n*(n+1)/2);
        cout << " density must be at least " << (density -2.*n/(n*(n+1))) << " and at most " << density << endl;
        //end debug

        //availablecols=n;
        //mergelist=new int[nblocks];
        //mergelistsize=0;
        // add elements i for each block in this form: for every block:
        // if k <= size of the remaining columns: fill the first k columns of the next block,
        // with row indices those of the current block,
        //
        // else
        // fill everything which remains and make it a unified block
        // and increase accordingly the blocks!

        // cycle on each block, block_ind, except for the last one:
        //find min and max:
        min=1e18;
        max=-1e18;
        for (block_ind=0;block_ind<nblocks;block_ind++){
            //compute min and max, to compute the elements of Q to add.
            for (i=0;i<sizes[block_ind];i++){
                for (j=0;j<sizes[block_ind];j++){
                    status=CPXgetqpcoef(env, lp, index_per_block[block_ind][i],index_per_block[block_ind][j],&val3);
                    if (val3>max) max= val3;
                    if (val3<min) min= val3;//set min and max values
                }
            }
        }

        block_ind=0;// now block_ind is the index of the first block that is not "absorbed"
        block_ind0=-1;
        it=0;//explored cols
        for (int vv=0;vv<kframe;vv++){
            for (int ii=sizes[block_ind];ii<n;ii++){//sizes grows. block_ind has all the previously added indices, of all the previous blocks.
                //compute the value
                val3= (int) (min + (1.*rand()/RAND_MAX) * (max-min));
                //debug:
                //cout << ii << " " << jj << ", " << val3 << endl;
                //add to Q:
                status = CPXchgqpcoef(env, lp, sortedcols[vv], sortedcols[ii], val3);//forse diviso per 2 no, va bene così
                //cout << sortedcols[vv] << " " << sortedcols[ii] << endl;
                //END debug
                if (status) cerr << "error in setting qpcoef " << status << endl;
            }
            //update following blocks:
            for (int jj=block_ind+1;jj<nblocks;jj++){
                //cout << jj << endl;
                index_per_block[jj][sizes[jj]]=sortedcols[vv];
//                if (blocktable[jj][vv]>-1) {
//                    cout << "!!!" << endl;
//                    cout << "indices: " << vv << endl;
//                    for (int iii=0;iii<blocktable[jj].size();iii++){
//                        cout << "block table [" << jj << "][" << iii << "] = " << blocktable[jj][iii] << endl;
//                    }
//                    cin.get();
//                }
                blocktable[jj][sortedcols[vv]]=sizes[jj];
                sizes[jj]++;
            }
            if (vv+1>=sizes[block_ind]) {//we update block_ind, so that we need to look simply at its dimension, to know whether we need to update it again or not
                //then this block is completed and absorbed in the next one and must be eliminated.
                //cout << " AHAH!" << endl;
                //it+=sizes[block_ind];//end of current block.
                block_ind0=block_ind;//index of last block that is absorbed.
                //cout << " block ind = " << block_ind << endl;
                block_ind++;// current block updated.
            }
        }
        //now we have to get rid of the first blocks until block_ind0
        for (int ii=block_ind0;ii>-1;ii--){
            nblocks--;
            blocktable.erase(blocktable.begin()+ii);
            sizes.erase(sizes.begin()+ii);
            index_per_block.erase(index_per_block.begin()+ii);
        }
//        cout << endl << nblocks << endl;
//        cout << sizes[0] << endl;
//        cout << sizes[1] << endl;
//        cout << sizes[2] << endl;
//        cout << sizes.size() << endl;
//        cout << blocktable.size() << endl;

        //deletions:
        delete[] sortedcols;
        /////////////////
        ///////
        ///
        /// updated obj, block structure... now we can go on!

        ///
        /// calculate QQ with obj function for density. Later, with qconstrs
        QQ = new int*[n];
        for (int i =0; i<n ; i++) QQ[i]= new int[n];

        for (int ii=0;ii<n;ii++){
            for (int jj=ii;jj<n;jj++){
                status = CPXgetqpcoef (env, lp, ii, jj, &val3);
                if (val3) {
                    QQ[ii][jj]=1;
                    QQ[jj][ii]=1;
                }
                else {
                    QQ[ii][jj]=0;
                    QQ[jj][ii]=0;
                }
            }
        }

        /////////////////////////////////////////////////

        density=0;
        for (int ii=0;ii<n;ii++){
            for (int jj=ii;jj<n;jj++){
                if (QQ[ii][jj]) density++;
            }
        }
        density/=(n*(n+1)/2);
        cout << "the density is... is ...: " << density << endl;
        /////////////////////////////////////////////////
        //density/=(n*(n+1)/2);
//      cout << "the density is: " << density << endl;
        //of the objective function!
        /////////////////////////////////////////////////
///////////////////////////////////
//objective function:
/////////////////////////////////////

//////////////////////////////////////////////////////////////
	Q0 = new double*[n];
	for (i=0;i<n;i++){
		Q0[i]=new double[i+1];
	}
	for(i=0;i<n;i++){
		for(j=0;j<=i;j++){
			status = CPXgetqpcoef(env, lp, i, j, &(Q0[i][j]));
			if (j==i) Q0[i][j]/=2.;
			if(status){
				fprintf (stderr, "Failed to get Q0 in qinstance constructor.\n");
			}
		}
	}

	qlin = new double[n];
	status = CPXgetobj(env, lp, qlin, 0, n-1);
	if (status){
		cout << "error in reading the linear part of the o.f." << endl;
		goto TERMINATE;
	}



//build the bigM:
//add the quadratic terms
	BIGM=0.;
	for(i=0;i<n;i++){
		for (j=0;j<n;j++){
			status=CPXgetqpcoef(env, lp, i,j,&coef);
			if (coef>0) BIGM += coef;
			if (coef<0) BIGM -= coef;
		}
	}
//add the linear terms

	for (i=0;i<n;i++){
		if (qlin[i]>0) BIGM += qlin[i];
		if (qlin[i]<0) BIGM -= qlin[i];
	}

	BIGM *= BIGM_perc;

/////////////////////////////////
//constraints
/////////////////////////////
	m = CPXgetnumrows(env, lp);//all the linear constraints.
	rmatspace_l=n;
	rmatspace_e=n;
	ml=0;
	me=0;
	sense = new char[m];
	status = CPXgetsense(env, lp, sense, 0, m-1);
	if (status) {
		fprintf (stderr, "Failed to getsense, linear constraints.\n");
		goto TERMINATE;
	}
	rhs = new double[m];
	status = CPXgetrhs(env, lp, rhs, 0, m-1);
	if(status){
		fprintf (stderr, "Failed to getrhs, linear constraints.\n");
		goto TERMINATE;
	}
//find the number of lower and equality constraints
	for (i=0;i<m;i++){
		if (sense[i]=='E'){
			me++;
		}
		else{
			ml++;
		}
	}

//populate the arrays of indices of which constraints are <= or =
	r_low_ind = new int[ml];
	r_eq_ind = new int[me];
	for (i=0;i<m;i++){
		if (sense[i]=='E'){
			r_eq_ind[cnt_e]=i;
			cnt_e++;
		}
		else{
			r_low_ind[cnt_l]=i;
			cnt_l++;
		}
	}

//lower constraints
//allocate memory for the arrays
	rhs_l = new double[ml];
	sense_l= new char[ml];
	rnzcnt_l = new int[ml];
	rmatbeg_l = new int*[ml];
	rmatind_l = new int*[ml];
	rmatval_l = new double*[ml];
	for(i=0;i<ml;i++){
		sense_l[i]='L';
		rmatbeg_l[i]=new int[1];
		rmatind_l[i]= new int[rmatspace_l];
		rmatval_l[i] = new double[rmatspace_l];
	}

//get the values of each constraint and set the rhs
//getrows prende solo la matrice dei vincoli
//per i vincoli quadratici, getqconstr prende tutto, anche il segno!
//per questo motivo, andrà cambiato per i vincoli di >=
	for (i = 0; i < ml; i++) {
		status = CPXgetrows (env, lp, &rnzcnt_l[i],
			rmatbeg_l[i], rmatind_l[i], rmatval_l[i],
			rmatspace_l, &rsurplus_l, r_low_ind[i], r_low_ind[i]);
		if(status){
			fprintf (stderr, "Failed to getrows_l.\n");
			goto TERMINATE;
		}
		//if(rsurplus_l) cout << "surplus " << rsurplus_l << endl;
		//rhs
		rhs_l[i]=rhs[r_low_ind[i]];

		//put >= constraints into <= form
		if(sense[r_low_ind[i]]=='G'){
			for(j=0;j<rnzcnt_l[i];j++){
				rmatval_l[i][j]*=-1.;
			}
			rhs_l[i]*=-1.;
		}
	}


// equality constraints

	rhs_e = new double[me];
	sense_e= new char[me];
	rnzcnt_e = new int[me];
	rmatbeg_e = new int*[me];
	rmatind_e = new int*[me];
	rmatval_e = new double*[me];
	for(i=0;i<me;i++){
		sense_e[i]= 'E';
		rmatbeg_e[i]=new int[1];
		rmatind_e[i]= new int[rmatspace_e];
		rmatval_e[i] = new double[rmatspace_e];
	}

	for (i = 0; i < me; i++) {
		status = CPXgetrows (env, lp, &rnzcnt_e[i],
			rmatbeg_e[i], rmatind_e[i], rmatval_e[i],
			rmatspace_e, &rsurplus_e, r_eq_ind[i], r_eq_ind[i]);
		if(status){
			fprintf (stderr, "Failed to getrows_e, status=%d.\n",status);
			goto TERMINATE;
		}
		//if(rsurplus_e) cout << "surplus " << rsurplus_e << endl;
		//rhs
		rhs_e[i]=rhs[r_eq_ind[i]];
	}



/////////////////////////////////////////////////
//bounds
///////////////////////////////
	lb=new double[n];
	ub=new double[n];
	status = CPXgetlb(env, lp, lb, 0, n-1);
	if (status) { cout << "error in getting lower bounds" << endl; goto TERMINATE;}
	status = CPXgetub(env, lp, ub, 0, n-1);
	if (status) { cout << "error in getting upper bounds" << endl; goto TERMINATE;}

//now, just before reading the quadratc constraints, looking if there are other to be added.
//add quadratized constraints (as specified) to the original problem and create a new problem:
	//rewrite_qconstrs(newname.c_str(), add_qc);
	//if (add_qc=='A' || add_qc == 'L')
//now read this new problem, to look for the quadratic constraints
	//status = CPXreadcopyprob(env,lp, newname.c_str(), NULL);
	//if ( status ) {
	//	fprintf (stderr, "Failed to read the source file.\n");
	//	goto TERMINATE;
	//}
//QUADRATIC constraints:

	mq=CPXgetnumqconstrs(env,lp);
//cout << "m= " << m << endl;
	m+=mq;
//cout << "m= " << m << endl;
	qclinnzcount=new int[mq];
	qcqnzcount=new int[mq];
	qcrhs=new double[mq];
	qcsense=new char[mq];
	qclinind=new int*[mq];
	qclinval=new double*[mq];
	qclinspace=new int[mq];
	qclinsurplus=new int[mq];
	qcquadrow=new int*[mq];
	qcquadcol=new int*[mq];
	qcquadval=new double*[mq];
	qcquadspace=new int[mq];
	qcquadsurplus=new int[mq];

	for(i=0;i<mq;i++){
		qclinspace[i]=n;
		qclinind[i]= new int[qclinspace[i]];
		qclinval[i]= new double[qclinspace[i]];
		qcquadspace[i]= n*n;
		qcquadrow[i]= new int[qcquadspace[i]];
		qcquadcol[i]= new int[qcquadspace[i]];
		qcquadval[i]= new double[qcquadspace[i]];
		status = CPXgetqconstr (env, lp, qclinnzcount+i, qcqnzcount+i,
			qcrhs+i, qcsense+i, qclinind[i], qclinval[i],
			qclinspace[i], qclinsurplus+i, qcquadrow[i], qcquadcol[i], qcquadval[i],
			qcquadspace[i], qcquadsurplus+i, i);

                //to calculate density:
                for (int contatore = 0; contatore < (qcquadspace[i]-qcquadsurplus[i]); contatore++){
                        int ind_row = qcquadrow[i][contatore];
                        int ind_col = qcquadcol[i][contatore];
                        QQ[ind_row][ind_col]=1;
                        QQ[ind_col][ind_row]=1;
                }

		//change >= constraints into <= constraints
		if(qcsense[i]=='G'){
			qcsense[i]='L';
		 	for(j=0;j<qclinnzcount[i];j++){
				qclinval[i][j]*=-1.;
			}
			for(j=0;j<qcqnzcount[i];j++){
				qcquadval[i][j]*=-1.;
			}
			qcrhs[i]*=-1.;
		}
	}


        //calculate density:
        /////////////////////////////////////////////////

        density=0;
        for (int ii=0;ii<n;ii++){
            for (int jj=ii;jj<n;jj++){
                if (QQ[ii][jj]) density++;
            }
        }
        density/=(n*(n+1)/2);
        cout << "the density is... is ...: " << density << endl;
        /////////////////////////////////////////////////
        ///
        ///
        /// WRITE THE PROBLEM!!!!
        ///
        /// new name: = name+"arrow"+k+_+seed.lp

        if(par_write){
            outname=outname.substr(0,outname.size()-3);//sure that it was .lp.
            outname.append("_arrow_");
            ss << kframe << "_" << seed << ".lp";
            outname.append(ss.str());
            //cout << outname << endl;
            found = outname.find_last_of("/");
            //cout << " path: " << outname.substr(0,found) << '\n';
            //cout << " file: " << outname.substr(found+1) << '\n';
            outname=outname.substr(found+1);
            //cout << outname << endl;
            outpath=out_path;
            outpath.append(outname);
            outname=outpath;
            //cout << outname << endl;
            status= CPXwriteprob(env,lp, outname.c_str(), NULL);
            if ( status ) {
                cout << "failed to write the new arrow lp problem"<<endl;
            }
        }
	
	if(BIGM<0){
	status = CPXreadcopyprob(env,lp, name, NULL);
	if ( status ) {
		fprintf (stderr, "Failed to read the actual source file.\n");
		goto TERMINATE;
	}
	initial_point=new double[n];
		if(probtype!=7){//solo se vincoli lineari
		cerr << "NOT a MIQP" << endl;
		goto TERMINATE;
		}
		status=	CPXchgprobtype(env,lp, CPXPROB_MILP);
		//rendere nulla la f.o.:
		varindices=new int[n];
		objvalues=new double[n];
		for (i=0;i<n;i++){
			varindices[i]=i;
			objvalues[i]=0.;
		}
		status=CPXchgobj (env, lp, n, varindices, objvalues);
		delete[] varindices;
		delete[] objvalues;
		//solve the problem
		status=CPXmipopt(env,lp);
		status=CPXgetx(env, lp, initial_point, 0, CPXgetnumcols(env, lp)-1);
	}//endif bigM<0
TERMINATE:

	delete[] r_low_ind;
	delete[] r_eq_ind;
	delete[] sense;
	delete[] rhs;
        for (i=0;i<n;i++){
            delete[] QQ[i];
        }
        delete[] QQ;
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

//////////////////////////////////////////////////////////////
//tests...

//cout << n << endl;
//cout << m << endl;
//cout << neq << endl;
//cout << ngeq << endl;
//cout << probtype << endl;

//////////////////

}//end constructor1




//default constructor

//qinstance::qinstance():name(const_cast<char*>("problem1")){}
qinstance::qinstance():vartype(NULL){
name =const_cast <char*>("problem1.lp");
}//end default constructor

///////////////
//destructor
/////////
qinstance::~qinstance(){
	if (vartype) delete [] vartype;
	//delete [] name;
	for(int i=0;i<n;i++) delete[] Q0[i];
	delete [] Q0;
	delete [] qlin;
	delete [] qclinnzcount;
	delete [] qcqnzcount;
	delete [] qcrhs;
	delete [] qcsense;
	delete [] qclinspace;
	delete [] qclinsurplus;
	delete [] qcquadspace;
	delete [] qcquadsurplus;
	delete [] rmatbeg_e;
	delete [] rmatind_e;
	delete [] rmatval_e;
	delete [] sense_e;
	delete [] rhs_e;
	delete [] rnzcnt_e;
	delete [] rmatbeg_l;
	delete [] rmatind_l;
	delete [] rmatval_l;
	delete [] sense_l;
	delete [] rhs_l;
	delete [] rnzcnt_l;
	delete [] lb;
	delete [] ub;
	for(int i=0;i<mq;i++){
		delete [] qclinind[i];
		delete [] qclinval[i];
		delete [] qcquadrow[i];
		delete [] qcquadcol[i];
		delete [] qcquadval[i];
	}
	delete [] qclinind;
	delete [] qclinval;
	delete [] qcquadrow;
	delete [] qcquadcol;
	delete [] qcquadval;

	if (initial_point) delete[] initial_point;

}//end destructor

// void qinstance::set_cont_relax(){
// 	if (vartype) {
// 		for (int i=0;i<n;i++){
// 			if (vartype[i]=='B') {
// 				lb[i]=0.;
// 				ub[i]=1.;
// 				vartype[i]='C';
// 			}
// 			if (vartype[i]!='C')
// 				vartype[i]='C';
// 		}//endfor_i
// 		if(probtype == 7) probtype = 5;
// 	}//endif_vartype
// }//end cont_relax
//
// void qinstance::set_binary(){
// 	if (vartype) {
// 		for (int i=0;i<n;i++){
// 			if (vartype[i]!='B') {
// 				vartype[i]='B';
// 			}
// 		}//endfor_i
// 	}//endif_vartype
// 	else {
// 		vartype = new char[n];
// 		for (int i=0;i<n;i++){
// 			vartype[i]='B';
// 		}
// 	}
// 	probtype = 7;
//
// }//end set_binary
//
// void qinstance::rewrite_pb(char* newname){
// //////////////////
// 	CPXENVptr env=NULL;
// 	CPXLPptr lp = NULL;
// 	int status = 0;
// 	int * indices = new int[n];
// 	env = CPXopenCPLEX(&status);
// 	if ( env == NULL ) {
// 		char  errmsg[CPXMESSAGEBUFSIZE];
// 		fprintf (stderr, "Could not open CPLEX environment.\n");
// 		CPXgeterrorstring (env, status, errmsg);
// 		fprintf (stderr, "%s", errmsg);
// 		goto TERMINATE;
// 	}
// 	lp = CPXcreateprob (env, &status, "cplex");
// 	if ( lp == NULL ) {
// 		fprintf (stderr, "Failed to create LP.\n");
// 		goto TERMINATE;
// 	}
// 	status = CPXreadcopyprob(env,lp, name, NULL);
// 	if ( status ) {
// 		fprintf (stderr, "Failed to read the source file.\n");
// 		goto TERMINATE;
// 	}
//
// //copy the current quadratic matrix:
// 	for (int i=0;i<n;i++){
// 		for(int j=i;j<n;j++){
// 			status = CPXchgqpcoef(env, lp, i, j, Q[i][j]);
// 			if (status){
// 				cout << "error in reading the Q matrix" << endl;
// 				goto TERMINATE;
// 			}
// 		}//endfor
// 	}//endfor
//
//
// 	for (int i=0;i<n;i++){
// 		indices[i]=i;
// 	}
// //copy in the problem te current type of variables. So, it has to be used after a function set_binary or set_cont_relax.
// 	if (vartype){
// 		status = CPXchgctype (env, lp, n, indices, vartype);
// 	}
// 	if ( status ) {
// 		fprintf (stderr, "Failed to change the type of the variables.\n");
// 		goto TERMINATE;
// 	}
//
// 	status = CPXwriteprob (env, lp, newname, NULL);
// 	if ( status ) {
// 		fprintf (stderr, "Failed to rewrite the problem.\n");
// 		goto TERMINATE;
// 	}
// ////////////////////////////////////
// TERMINATE:
// 	delete[] indices;
//
// //free the problem object
// 	if ( lp != NULL ) {
// 		status = CPXfreeprob (env, &lp);
// 		if ( status ) {
// 			fprintf (stderr, "CPXfreeprob failed, error code %d.\n", status);
// 		}
// 	}
//
// //close the CPLEX environment
// 	if ( env != NULL ) {
// 		status = CPXcloseCPLEX (&env);
// 		if ( status ) {
// 			char  errmsg[CPXMESSAGEBUFSIZE];
// 			fprintf (stderr, "Could not close CPLEX environment.\n");
// 			CPXgeterrorstring (env, status, errmsg);
// 			fprintf (stderr, "%s", errmsg);
// 		}
// 	}
//
// }//end rewrite_pb

// void qinstance::reset(){
// 	qinstance backup(name);
// 	*this=backup;
// }
//
// void qinstance::increase_diag(double eps){
// 	for (int i=0;i<n;i++){
// 		Q[i][i]+=eps;
// 	}

// }//end_increase_diag

////////////////////////////////// SOLVE /////////////////////////

//la dimentico questa, uso solo le due successive.
/*
void qinstance::solve(int par_alg, int par_master, int par_pricing, int CR){
//initialization
	xopt.resize(n);
	sol=0.;
	k=0;
	dimlast =0;//forse inutili...
//tempi da misurare...?
//solve
	switch (par_alg) {
	case 1:
		solveqpCplex(this,5, CR);
		break;

	case 2:
		iBBSDstart = clock();
		solveiqpBBSD(this, par_master, par_pricing);
		break;
	default:
		solveqpSD(this, par_master, par_pricing, NULL);

	}//end switch

}//end solve

*/


SolverStats qinstance::solve(int par_pricing){
//initialization
	//xopt.resize(n);
	sol=0.;
	k=0;
	dimlast =0;

//solve
	return solveCPR(this, par_pricing);
	//
	// if (probtype == 5){
	// 	int temp = pricingint;
	// 	pricingint=0;
	// 	integersol=0;
	// 	solveqpSD(this, par_master, par_pricing, NULL);
	// 	pricingint=temp;
	// }
	// else if (CR){
	// 	integersol=0;
	// 	solveqpSD(this, par_master, par_pricing, NULL);
	// }//end else if
	// else {
	// 	integersol=1;
	// 	solveiqpBBSD(this, par_master, par_pricing);
	// }//endelse

}//end solve

void qinstance::rewrite_qconstrs(const char* newname,char c){//c='N'(no), or 'A' (all), or 'L'(lower ineqs only).
	CPXENVptr env=NULL;
	CPXLPptr lp = NULL;
	int status = 0;
	int i, j,k;
	int** quadrow=NULL;
	int** quadcol=NULL;
	double** quadval=NULL;
	int dim;
	int quadnzcnt;
//debug:
//int *indices = new int[n];
//double* objvalues = new double[n];
//Reads the file with Cplex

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
// create the problem:
	lp = CPXcreateprob (env, &status, "cplex");
//check if an error occurs:
	if ( lp == NULL ) {
		fprintf (stderr, "Failed to create LP.\n");
		goto TERMINATE;
	}
//populate
	status = CPXreadcopyprob(env,lp, name, NULL);
	if ( status ) {
		fprintf (stderr, "Failed to read the source file.\n");
		goto TERMINATE;
	}

//////////////////
//////////////////////

// ora costruisco il vettore quadratizzato
//con vettore di indici di riga, indici di colonna e valori
	quadrow= new int*[me];
	quadcol= new int*[me];
	quadval= new double*[me];

	for(i=0;i<me;i++){//for every equality constraint
		dim=rnzcnt_e[i];
		quadnzcnt=dim*dim;
		quadrow[i]= new int[quadnzcnt];
		quadcol[i]= new int[quadnzcnt];
		quadval[i]= new double[quadnzcnt];
		for(j=0;j<dim;j++){
			for(k=0;k<dim;k++){
				quadrow[i][dim*j+k]=rmatind_e[i][j];
				quadcol[i][dim*j+k]=rmatind_e[i][k];
				quadval[i][dim*j+k]=rmatval_e[i][j]*rmatval_e[i][k];
			}
		}
		//per ogni vincolo di uguaglianza aggiunge un (DUE) vincolo quadratico.
		//parte lineare nulle
		//parte quadratica uguale a aa^T. a è rmatval_e[i]; con opportun indici.
		//rhs il rhs al quadrato
		if (c=='A'){
			status = CPXaddqconstr (env, lp, 0, quadnzcnt, rhs_e[i]*rhs_e[i],
			'L', NULL, NULL,
			quadrow[i], quadcol[i], quadval[i], NULL);
			if ( status ) {
						cout<<"failed to add q constraint-lower"<<endl;
			}
			status = CPXaddqconstr (env, lp, 0, quadnzcnt, rhs_e[i]*rhs_e[i],
			'G', NULL, NULL,
			quadrow[i], quadcol[i], quadval[i], NULL);
			if ( status ) {
						cout<<"failed to add q constraint-greater"<<endl;
			}
		}//endif_c=='A'

		if (c=='L'){
			status = CPXaddqconstr (env, lp, 0, quadnzcnt, rhs_e[i]*rhs_e[i],
			'L', NULL, NULL,
			quadrow[i], quadcol[i], quadval[i], NULL);
			if ( status ) {
						cout<<"failed to add q constraint-lower"<<endl;
			}
		}//endif_c=='L'

		delete[] quadrow[i];
		delete[] quadcol[i];
		delete[] quadval[i];

	}
	delete[] quadrow;
	delete[] quadcol;
	delete[] quadval;
//se non c'è la parte lineare:
//suppongo che non ci sia

//for (i=0;i<n;i++){
//	indices[i]=i;
//	objvalues[i]=0.;
//}
//chgobj con gli zeri e scrivere scrive gli zeri?
//status= CPXchgobj(env, lp, n, indices, objvalues);
//if (status) cout << "failed to put 0 obj values."<< endl;
	//now, rewrite the problem:
	status= CPXwriteprob(env,lp, newname, NULL);
	if ( status ) {
		cout<<"failed to write the modified lp problem"<<endl;
	}


//delete[] indices;
//delete[] objvalues;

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

}//end_rewriteqconstrs








//////////////////////////////////////// end document //////////////////////////////////////
