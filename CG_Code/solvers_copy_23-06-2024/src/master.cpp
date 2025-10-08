#include <iostream>
using std::cout;
using std::endl;
#include "master.h"
#include "parameters.h"
#include <fstream>
#include <time.h>
#include <string.h>
#include <cmath>
#include "globalvariables.h"


#define min(a,b) ((a) < (b) ? (a) : (b))
#define max(a,b) ((a) > (b) ? (a) : (b))

//definitions of the methods of masterprogram.
//constructor:
//constructs the problem with an artificial column
//the method addcol will add a column at each cicle.
master::master(CPXENVptr _env, const qinstance * _pb): pb(_pb), dimmu(0), dimy(0), duals(NULL), solmaster(0) {
	env=_env;
	lp=NULL;
	status=0;
	int i,j,l;
	int count=0;
	// create the problem:
	lp = CPXcreateprob (env, &status, "master");
	 //check if an error occurs:
	if ( lp == NULL ) {
		fprintf (stderr, "Failed to create LP in master.\n");
		return;
	}
	//double bigM=100.;
	n=pb->n;
	mq=pb->mq;
	ml=pb->ml;
	me=pb->me;
	m=pb->m;
	nblocks=pb->nblocks;
	ninitialcols=0;//updated at the end of constructor.
//debug

//cout << n << endl;
//cout << mq << endl;
//cout << ml << endl;
//cout << me << endl;
//cout << m << endl;
//cout << nblocks << endl;


//end debug

	Xnames = NULL;
	muname = new char*[1];//perchè? Tasi.
	muname[0]= new char[50];
	dimmubl = new int[nblocks];
	for(l=0;l<nblocks;l++){
		dimmubl[l]=0;
	}
	if (BIGM>=0){
		M.resize(m,BIGM);//BigM è letto in ingresso
		}//endif_BIGM>=0
//cout << M[0] << endl;
//VARIABLES X:

//ADD linear part on the diagonal of Q only when add to the cplex problem. Same for the constraints.  ???
//ADD variables X to the problem, with objective function
	dimX=n*(n+1)/2;
	DcolsX= new int*[n];
	double objvals= 0.;
	//double lbX=-CPX_INFBOUND;
	for(i=0;i<n;i++){
		DcolsX[i]= new int[i+1];//i>=j.
	}
	count=0;
	for(i=0;i<n;i++){
		for(j=0;j<=i;j++){
			delete[] Xnames;
			Xnames=new char[50];
			sprintf(Xnames,"x(%d,%d)",i,j);
			objvals=pb->Q0[i][j];
			if(j==i) objvals+=pb->qlin[i];
			DcolsX[i][j]=count;
			status = CPXnewcols (env, lp, 1, &objvals, NULL, NULL, NULL, &Xnames);
			//status = CPXnewcols (env, lp, 1, &objvals, &lbX, NULL, NULL, Xnames);
			if (status) cout << "error in adding X variables" << endl;
			count++;
		}
	}
        //get number of X columns.
        int numcolsX=CPXgetnumcols(env, lp);
	count=0;
//ADD constraints
	int rmatbeg[]={0};
	//double rhs_Al
//at first the linear ones: I put the coefficients on the diagonal.
	int* rmatind = NULL;
	double* rmatval = NULL;
	rownames=new char[50];

//lowe inequalities, then equalities; then quadratic.
//<=:
	for(i=0;i<ml;i++){
		rmatind = new int[pb->rnzcnt_l[i]];
		rmatval = new double[pb->rnzcnt_l[i]];
		for(j=0;j<pb->rnzcnt_l[i];j++){
			rmatind[j]= DcolsX[pb->rmatind_l[i][j]][pb->rmatind_l[i][j]];
			rmatval[j]= pb->rmatval_l[i][j];
		}
		sprintf(rownames,"Al_%d",i);//ristampa giusto? Vedremo!

		status = CPXaddrows(env, lp, 0, 1, pb->rnzcnt_l[i], pb->rhs_l+i, pb->sense_l+i, rmatbeg, rmatind, rmatval, NULL, &rownames);
		if (status) cout << "error in adding original inequality constraints" << endl;

		delete[] rmatind;
		delete[] rmatval;
		
	}

//=:
	for(i=0;i<me;i++){
		rmatind = new int[pb->rnzcnt_e[i]];
		rmatval = new double[pb->rnzcnt_e[i]];
		for(j=0;j<pb->rnzcnt_e[i];j++){
			rmatind[j]= DcolsX[pb->rmatind_e[i][j]][pb->rmatind_e[i][j]];
			rmatval[j]= pb->rmatval_e[i][j];
		}
		sprintf(rownames,"Ae_%d",i);

		status = CPXaddrows(env, lp, 0, 1, pb->rnzcnt_e[i], pb->rhs_e+i, pb->sense_e+i, rmatbeg, rmatind, rmatval, NULL, &rownames);
		if (status) cout << "error in adding original equality constraints" << endl;

		delete[] rmatind;
		delete[] rmatval;

	}

//quadratic: 
	int qc_rnzcnt = 0;
	double * qclinvals= new double[n];

	for(i=0;i<mq;i++){
		for (j=0;j<n;j++){
			qclinvals[j]=0.;
		}
//cout << pb->qclinnzcount[i] << endl;
//initialize linear terms with the linear terms :)
		for(j=0;j<pb->qclinnzcount[i];j++){
			qclinvals[pb->qclinind[i][j]]=pb->qclinval[i][j];
		}
//now add the quadratic diagonal terms
		for(j=0;j<pb->qcqnzcount[i];j++){
			if (pb->qcquadrow[i][j]==pb->qcquadcol[i][j]) {
				qclinvals[pb->qcquadrow[i][j]]+=pb->qcquadval[i][j];
			}
		}
//linvals updated with the elements to put on the diagonal
//now add the original quadratic constraint to the problem
		qc_rnzcnt = pb->qcqnzcount[i];
		rmatind = new int[qc_rnzcnt];
		rmatval = new double[qc_rnzcnt];
		for(j=0;j<qc_rnzcnt;j++){
			//tmp=... if Irow < col ... do...
			rmatind[j]= DcolsX[pb->qcquadrow[i][j]][pb->qcquadcol[i][j]];
			rmatval[j]= pb->qcquadval[i][j];
		}
		sprintf(rownames,"Aq_%d",i);

		status = CPXaddrows(env, lp, 0, 1, qc_rnzcnt, pb->qcrhs+i, pb->qcsense+i, rmatbeg, rmatind, rmatval, NULL, &rownames);
		if (status) cout << "error in adding original quad constraints" << endl;

		delete[] rmatind;
		delete[] rmatval;

		//add linear terms on the diagonal:
		for(j=0;j<n;j++){
			status = CPXchgcoef(env, lp, CPXgetnumrows(env,lp)-1, DcolsX[j][j],qclinvals[j]);
			if (status) cout << "error in changing diagonal coefficients in q constraints" << endl;
		}
		//should be OK. Check.
	}

	delete[] qclinvals;

//additional variables for the original constraints.
	ynames = new char*[m];//a bigM for any of the original constraints.
	dimy=m;
	for(int i=0;i<m;i++){
		ynames[i]=new char[50];
		sprintf(ynames[i],"ext_%d",i);
	}


//add the extra columns, "y"s, one for each constraint 

        int * cmatbeg = new int[m];
        int* cmatind = new int[m];
        double* cmatval = new double[m];
        for(i=0;i<m;i++){
                cmatbeg[i]=i;
                cmatind[i]=i;
        }
        for(i=0;i<ml;i++){
		cmatval[i]=pb->rhs_l[i];
	}
	for(i=0;i<me;i++){
		cmatval[i+ml]=pb->rhs_e[i];
	}
	for(i=0;i<mq;i++){
		cmatval[i+ml+me]=pb->qcrhs[i];
	}

	status = CPXaddcols (env, lp, m, m, &M[0], cmatbeg, cmatind, cmatval, NULL, NULL, ynames);
	if (status) cout << "error in adding fictitious variables" << endl;


        //remove the variables y which are useless: those for the <= b with b>0.
        char* sense= new char[m];
        double* rhs= new double[m];
        status = CPXgetrhs (env, lp, rhs, 0, m-1);
        if (status) cerr << "master constructor: Failed getsense for y" << endl;
        status = CPXgetsense (env, lp, sense, 0, m-1);
        if (status) cerr << "master constructor: Failed getrhs for y" << endl;
        for (i=m-1;i>-1;i--){
            if ((sense[i]=='L'&& rhs[i]>=0) || (sense[i]=='G' && rhs[i] <=0)){
                //remove corresponding y variable:
                //cout << "ne ho tolto uno: " << i << endl;
                status = CPXdelcols (env, lp, numcolsX+ i, numcolsX+ i);
                if (status) cerr << "master constructor: Failed delcol y" << endl;
                dimy--;
            }
        }
        delete[] rhs;
        delete[] sense;

//add Y variables, one Y for each block
	count=CPXgetnumcols(env, lp);//right! Not +-1
	DcolsY = new int **[nblocks];
	int dimblock;
	for(l=0;l<nblocks;l++){
		dimblock = pb->sizes[l];
		DcolsY[l]= new int*[dimblock];
		//double lbX=-CPX_INFBOUND;
		for(i=0;i<dimblock;i++){
			DcolsY[l][i]= new int[i+1];//i>=j.
		}
		for(i=0;i<dimblock;i++){
			for(j=0;j<=i;j++){
				Ynames=new char[50];
				sprintf(Ynames,"Y_b%d_%d,%d",l,i,j);
				DcolsY[l][i][j]=count;
				status = CPXnewcols (env, lp, 1, NULL, NULL, NULL, NULL, &Ynames);
				if (status) cout << "error in adding Y variables" << endl;
				count++;
			}
		}
	}//end cycle on each block.

//add intersection constraints.
//one for each element: for each block, for each element in the block: rmatind and rmatval have 2 elements!
//type X-Y=0.
	rmatind= new int[2];
	rmatval = new double[2];
	rmatval[0] = 1.;
	rmatval[1] = -1.;

//NULL on rhs and sense means equality, with rhs=0.

	for(l=0;l<nblocks;l++){
		int countx=0;
		int county=0;
		for(i=0;i<n;i++){
			if (pb->blocktable[l][i]>-1){
				county=0;
				for(j=0;j<=i;j++){
					if (pb->blocktable[l][j]>-1){
						sprintf(rownames,"int_b%d_%d_%d",l,i,j);
						rmatind[0]= DcolsX[i][j];
						rmatind[1]= DcolsY[l][countx][county];
						status = CPXaddrows (env, lp, 0, 1, 2, NULL, NULL, rmatbeg, rmatind, rmatval, NULL, &rownames);
						county++;
					}//endif j
				}//endfor j
				countx++;
			}//end if i
		}//end i
	}//end block

	delete[] rmatind;
	delete[] rmatval;

//add "convex combination" constraints. (empty, clearly) Y - sum_mu =0
	count = CPXgetnumrows(env, lp);//serve per le variabili duali, adesso vediamo!
//dictionaries for the last constraints:
	Drowsconvcomb = new int **[nblocks];
	for(l=0;l<nblocks;l++){
		dimblock = pb->sizes[l];
		Drowsconvcomb[l]= new int*[dimblock];
		for(i=0;i<dimblock;i++){
			Drowsconvcomb[l][i]= new int[i+1];//i>=j.
			for(j=0;j<=i;j++){
				Drowsconvcomb[l][i][j]=count;
				count++;
			}
		}	
	}//endfor l

//a constraint per element of Y.
//of type +Y=0
	rmatind = new int[1];
	rmatval = new double[1];
	rmatval[0] = 1.;
	for(l=0;l<nblocks;l++){
		dimblock = pb->sizes[l];
		for(i=0;i<dimblock;i++){
			for(j=0;j<=i;j++){
				sprintf(rownames,"convcomb_b%d_%d_%d",l,i,j);
				rmatind[0]= DcolsY[l][i][j];
				status = CPXaddrows (env, lp, 0, 1, 1, NULL, NULL, rmatbeg, rmatind, rmatval, NULL, &rownames);
			}//endfor j

		}//end i
	}//end block

	delete[] rmatind;
	delete[] rmatval;


//simplex constraint
//a simplex for each block!!!
	char ** simname=NULL;
	count = CPXgetnumrows(env, lp);
	Drowsconvexity = new int[nblocks];
	for(l=0;l<nblocks;l++){
		Drowsconvexity[l]=count;
		count++;
		simname = new char*[1];
		simname[0]= new char[20];
		sprintf(simname[0],"s_%d",l);
		double rhs[] = {1};
		char   sense[] = {'L'};
		int    rmatbeg[] = {0};
		int    rmatind[] = {0};
		double rmatval[] = {0};
		if(BIGM<0)
			rmatval[0] = 0;
		status = CPXaddrows(env, lp, 0, 1, 0, rhs, sense, rmatbeg, rmatind, rmatval, NULL, simname);
		if (status) cout << "error in adding simplex constraints" << endl;
		delete[] simname[0];
		delete[] simname;
	}
//bounds 
//delete vari:
	delete[] cmatbeg;
	delete[] cmatind;
	delete[] cmatval;

//size of red costs and optvector:
	count=CPXgetnumcols(env, lp);
        ninitialcols=count;
        //rc master and rc history of size dimmu!!
        rcmaster.resize(dimmu);
        rchistory.resize(dimmu,0);
	xmaster.resize(n);

//structures for the dual variables constraints:
	count = CPXgetnumrows(env, lp);
	duals = new double[count];
	for(i=0;i<count;i++){
		duals[i]=0.;
	}
	duals_conv= new double[nblocks];
	Duals_matrix = new double **[nblocks];
	for(l=0;l<nblocks;l++){
		duals_conv[l]=0.;
		dimblock = pb->sizes[l];
		Duals_matrix[l]= new double*[dimblock];
		for(i=0;i<dimblock;i++){
			Duals_matrix[l][i]= new double[i+1];//i>=j.
			for(j=0;j<=i;j++){
				Duals_matrix[l][i][j]=0.;
			}
		}	
	}//endfor l
//debug
}//end constructor

////////////////////
//destructor:

master::~master(){
	for(int i=0;i<n;i++){
		delete[] DcolsX[i];
	}
	delete[] DcolsX;
	for(int l=0;l<nblocks;l++){
		for(int i=0;i<pb->sizes[l];i++){
			delete[] DcolsY[l][i];
			delete[] Drowsconvcomb[l][i];
			delete[] Duals_matrix[l][i];
		}
		delete[] DcolsY[l];
		delete[] Drowsconvcomb[l];
		delete[] Duals_matrix[l];
	
	}
	delete[] DcolsY;
	delete[] Drowsconvcomb;
	delete[] Drowsconvexity;
	delete[] Duals_matrix;
	delete[] duals;
	delete[] duals_conv;

	delete[] Xnames;
	delete[] Ynames;
	delete[] muname[0];
	delete[] muname;
	for(int i=0;i<m;i++){
		delete[] ynames[i];
	}
	delete[] ynames;
	delete[] rownames;

	delete[] dimmubl;

	if ( lp != NULL ) {
		status = CPXfreeprob (env, &lp);
		if ( status ) {
			fprintf (stderr, "CPXfreeprob failed, error code %d.\n", status);
		}
	}

}//end destructor

//methods
////////////////////////////////////////////
//write master problem:
int master::write(){
	string s1= "master_";
	string s2=pb->name;
	string s3= s1+s2;
	return CPXwriteprob(env,lp, s3.c_str(), NULL);
}//end write


int master::write(char* newname){
	return CPXwriteprob(env,lp, newname, NULL);
}//end write

////////////////////////////////////////

//solve:
void master::solve(){
//solve
	status = CPXlpopt (env, lp);

	ms->write((char*)"master_final_multi.lp");
//	debug
	// cout << "master. " << CPXgetstat(env,lp) << endl;
	if ( status ) {
		cout<<"failed to solve the master. Problem = " << pb->name <<endl;
	}
//getduals
	status = CPXgetpi (env, lp, duals, 0, CPXgetnumrows(env,lp)-1);

	if ( status ) {
		cout<<"failed to get the dual variables. Problem name = " << pb->name <<endl;
	}
	for(int l=0;l<nblocks;l++){
		for(int i=0;i<pb->sizes[l];i++){
			for (int j=0;j<=i;j++){
				Duals_matrix[l][i][j]=duals[Drowsconvcomb[l][i][j]];
			}//endfor j
		}//endfor i
		duals_conv[l]=duals[Drowsconvexity[l]];
	}//endfor_l
//getsol
	status=CPXgetobjval(env, lp, &solmaster);
	if(status) fprintf (stderr, "master CPXgetobjval, error code %d.\n", status);
//getx:
	double* optxmaster= new double[CPXgetnumcols(env,lp)];
	status= CPXgetx(env, lp, optxmaster, 0, CPXgetnumcols(env,lp)-1);
	if (status) {
		cout << "Failed to get master optimal vector, solve. Instance:" << pb->name << endl;
	}
	for (int i=0;i<n;i++){
                xmaster[i]=optxmaster[DcolsX[i][i]];//since x_i^2=x_i
	}

	delete[] optxmaster;
//getred cost
	double*dj= new double[CPXgetnumcols(env,lp)];
	status=CPXgetdj(env, lp, dj, 0, CPXgetnumcols(env,lp)-1);
	if ( status ) {
		cout<<"failed to get the reduced costs. Problem name = " << pb->name <<endl;
	}
        for (int i=0;i<dimmu;i++){
                rcmaster[i]=dj[i+ninitialcols];
                if(rcmaster[i]> TOL_REDCOSTS){
                    rchistory[i]++;
                }
                else{
                    rchistory[i]=0;
                }
	}

	delete[] dj;

	

	return;
}//end solve


/////////////////////////////////////////////////////////////////////////
//Addcol
//so that I have Y - sum mu Y_0 =0
void master::addcol( double* xp, int l){//xp has dim equal to the block dim l
	int i,j;
	rcmaster.push_back(0);
        rchistory.push_back(0);
	dimmu++;//colonne mu totali.
	dimmubl[l]++;//vector of size mu dim for each block... which I’m not deleting for now when I remove columns, because I haven’t gotten to that part yet.
	sprintf(muname[0],"mu_b%d_%d",l,dimmubl[l]);//that actually if I delete columns the names will repeat... then I won’t lower dimmubl when I delete columns, and ok!

	int count=0;
	int cmatbeg[]={0};
	int* cmatind=new int[(pb->sizes[l])*(pb->sizes[l])];

	for(i=0;i<pb->sizes[l];i++){
		if(xp[i]){
			for(j=0;j<=i;j++){
				if(xp[j]){
					cmatind[count]=Drowsconvcomb[l][i][j];
					count++;
				}//end if xp[j] too
			}//end for j
		}//end if xp[i]
	}//end for i
	cmatind[count]=Drowsconvexity[l];
	count++;
	double* cmatval=new double[count];
	for(i=0;i<count-1;i++){
		cmatval[i]=-1.;
	}//endfor i su cmatval
	cmatval[count-1]=1.;//last one is +1, simplex constraint
	
//add the new column to the program:
	status=CPXaddcols(env, lp, 1, count, NULL, cmatbeg, cmatind, cmatval, NULL, NULL, muname);
	if (status) {
		fprintf (stderr, "Failed column addition, column number = %d. ", dimmu);
	}

	delete[] cmatind;
	delete[] cmatval;
	return;

}//end addcol_master


void master::addallxp(int l){
//adds all the binary columns in block l to the master.
	int dim= pb->sizes[l];
	double * v= new double[dim];
	int a,b;
	int i;
	for (b=1;b< pow(2, dim); b++){
		a=b;
		for(i=0;i<dim;i++){
			v[i]= a % 2;
			a= a/2;
		}//end for i
		master::addcol(v, l);
	}//endfor b
	delete[] v;

}//end addallxp


////////////
//removezeros: removes the y variables that are equal to 0.

//void master::removeyzeros(double p){
////simply removes p % of artificial y vars
//        int status=0;
//        int dim=dimy;
//        vector <double >::iterator itvec=rcmaster.begin();

//        for(int i=dim-1;i>-1;i--){
//                if(rcmaster[i]>TOL_REMOVE_EXTR_POINTS && (rand()*1./RAND_MAX <= p)){
//                        status = CPXdelcols (env, lp, i, i);
//                        itvec=rcmaster.begin();
//                        rcmaster.erase(itvec+i);
//                        itvec=xmaster.begin();
//                        xmaster.erase(itvec+i);
//                        dimy--;
//                }
//        }

//}//end removeyzeros

void master::removemuzeros(double p, int N){
    //removes p % of mus which have +ve red costs for at least N its
	int status=0;
	double q;
	//int dim=CPXgetnumcols(env, lp);
	//vector<vector <double > >::iterator it=xps.begin();
        vector <double >::iterator itvec1;
        itvec1=rcmaster.begin();
        vector <int >::iterator itvec2;
        itvec2=rchistory.begin();
        for(int i=dimmu-1;i>-1;i--){
		q=rand()*1./RAND_MAX;
                if(rchistory[i]>=N && (q <= p)){
                        status = CPXdelcols (env, lp, i+ninitialcols, i+ninitialcols);
                        rcmaster.erase(itvec1+i);
                        rchistory.erase(itvec2+i);
			dimmu--;
		}
	}

}//end removemucolumns


//removeallzeros: removes all vars with +ve red cost.
void master::removeallzeros(){
    removemuzeros(1,0);
}//end removeallzeros


double* master::getduals(){
	return duals;
}//endgetduals

double** master::getdualsmatrix(int l){
	return Duals_matrix[l];
}//endgetdualsmatrix

double master::getdualsconv(int l){
	return duals_conv[l];
}//endgetduals-conv

vector <double> master::getredcost(){
	return rcmaster;
}//endgetredcost

//getx
vector <double> master::getx(){
	return xmaster;
}//endgetx
//getsol
double master::getsol() {
	return solmaster;
}//end getsol

int master::getdim() {
   return dimmu;
}
int master::getdimy() {
   return dimy;
}

int master::getnumblocks() {
   return nblocks;
}

int master::getsizeblock(int l) {
   return pb->sizes[l];
}



//



