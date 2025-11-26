#include <iostream>
using std::cout;
using std::endl;

#include "solvers.h"
#include "master.h"
#include "pricing.h"
#include "parameters.h"
#include "globalvariables.h"
//#include <assert.h>
#include <cmath>
#include <time.h>
#include <fstream>

#define n_els(a) (sizeof(a)/sizeof(a[0]))

void shuffle_array(int*, int n); // randomly permutes indices of array of size n
double* swapentries(double* array, int dim, double p);





//void solveqpSD(qinstance* pb, int par_master, int par_pricing, CPXENVptr env, mastersolver * master, subsolver * sub){
SolverStats solveCPR(qinstance* pb, int par_pricing) {
    /*
     
    */
    srand(0);
    int n = pb->n;
    int nblocks = pb->nblocks;
    int m = pb->m;
    int status = 0;
    //double temp=1e20;
    double old_sol = -1e20;
    double sum = 0;
    double red_cost = 0.;
    int i, j, l, l_ind, dim = 0;
    int* orderblocks = new int[nblocks];
    double* duals = NULL;
    double** Duals_matrix = NULL;
    double duals_conv = 0.;
    double* xp = NULL;
    double* xpnew = NULL;
    double* xpool = new double[n];
    double* xpoolmaster = new double[n]; // contains the opt for the master with the right dimension (dimension of the block) and the rest is 0
    
    for (i = 0; i < n; i++) {
        xpoolmaster[i] = 0.;
    }
    for (i = 0; i < nblocks; i++) {
        orderblocks[i] = i;
    }

    int dimblock = 0;
    int numsolns = 0;      // number of solutions in the solution pool
    int columncounter = 0;
    int enough = 0;        // when we have enough columns from the blocks, we pass to the master.

    int blocks_processed = 0;         // <<< ADDED: nombre de blocs traités
    
    std::vector<bool> stop(nblocks, false); // stop[l] = true si on ne traite plus le bloc l
    std::vector<std::vector<char>> solver_sequence(nblocks); // ex : ['Q', 'Q', 'C', 'Q']
    std::vector<bool> stop_quantum(nblocks, false); // stop_quantum[l] = true si on arrête d'utiliser le solveur quantique pour le bloc l

    //Stat sur la résolution quantique
    SolverStats stats;
    stats.solver_sequence.resize(nblocks);
    stats.count_Q.assign(nblocks, 0);
    stats.count_C.assign(nblocks, 0);
    stats.first_C_index.assign(nblocks, -1);
    stats.last_Q_index.assign(nblocks, -1);

    //debug
    //char* nome= new char[50];
    //double* masterx = new double[10000];
    vector <double> xoptmaster;
    //vector < vector < double> > oopp;
    clock_t clock_go, clock_stop, master_go, master_stop, sub_go, sub_stop, sub_gosolver;
    double duration;

    clock_go = clock();
    //////////////////////////////////////////////////////////////////////////////////////
    //////////////////////////////////////////////////////////////////////////////////////

    // Create Cplex environment:
    CPXENVptr env = CPXopenCPLEX(&status);

    //check if an error occurs:
    if (env == NULL) {
        char errmsg[CPXMESSAGEBUFSIZE];
        fprintf(stderr, "Could not open CPLEX environment.\n");
        CPXgeterrorstring(env, status, errmsg);
        fprintf(stderr, "%s", errmsg);
        goto TERMINATE;
    }

    CPXsetintparam(env, CPX_PARAM_THREADS, 1);

    // Define master and subprograms:

    //cout << "creo pricing " << endl;
    sub = new pricing(env, pb, par_pricing);
    //debug
    //sprintf(nome, "pricing0.lp");
    //cout << sub->write(nome) << endl;
    //cin.get();

    //start by creating the first master:
    //cout << "creo master " << endl;
    ms = new master(env, pb); // per ora leggo i blocchi dal pricing. Poi andrà fatto molto meglio!!
    //debug
    //sprintf(nome, "master0.lp");
    //cout << ms->write(nome) << endl;

    //debug, holds only if lin constraints and BIGM<0;
    //if (BIGM<0){
    //    ms->addcol(pb->initial_point);
    //    ms->solve();
    //    //debug
    //    //sprintf(nome, "master1.lp");
    //    //cout << ms->write(nome) << endl;
    //    //cout << "sol1 = " << ms->getsol() << endl;
    //    cout << "number columns= " << ms->getdim() 
    //         << "\tnumber extra variables= " << ms->getdimy() << endl;
    //    ms->removezeros();//remove the extra variables y that are already equal to 0 in the solution. Spero tutte
    //    cout << "number columns= " << ms->getdim() 
    //         << "\tnumber extra variables= " << ms->getdimy() << endl;
    //    //sprintf(nome, "master2.lp");
    //    //cout << ms->write(nome) << endl;
    //}
    //debug
    //oopp = ms->getxps();
    //for (i = 0; i < (oopp[0]).size(); i++) {
    //    cout << "xopt[" << i << "] = " << oopp[0][i] << endl;
    //}

    //sprintf(nome, "masteruno.lp");
    //cout << ms->write(nome) << endl;
    //ms->solve();
    //cout << "sol1 = " << ms->getsol() << endl;
    //cout << "number columns= " << ms->getdim() 
    //     << "\tnumber extra variables= " << ms->getdimy() << endl;
    //ms->removezeros();//remove the extra variables y that are already equal to 0 in the solution. Spero tutte
    //cout << "number columns= " << ms->getdim() 
    //     << "\tnumber extra variables= " << ms->getdimy() << endl;

    /////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////           START CYCLE               //////////////////////////////////////////////////////////////////////////
    //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    for (j = 0; j < maxit; j++) {
        //debug:
        if (j % 100 == 0) cout << "-----------  It. " << j << "  ---------------" << endl;
        //cout << "risolvo master " << endl;
        cout << "sol = " << sol << endl;

        master_go = clock();
        ms->solve();
        master_stop = clock();

        time_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
        time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;

        master_go = clock();
        if (masterdel == 1) {
            if (!(j % 5)) ms->removemuzeros(0.2, 10);
        } // endif masterdel1
        else if (masterdel == 2) {
            if (!(j % 10)) ms->removemuzeros(0.5, 10);
        } // endif_masterdel2
        else if (masterdel == 3) {
            if (!(j % 20)) ms->removeallzeros();
        } // endif_masterdel2

        old_sol = sol;
        sol = ms->getsol();
        //xoptmaster = ms->getx();
        //cout << "xopt master: " << endl;
        //for (i = 0; i < n; i++) {
        //    if (xoptmaster[i]) cout << "xopt[" << i << "] = " << xoptmaster[i] << endl;
        //}
        if (j % 100 == 0) cout << "sol = " << sol << endl;
        //cout << "sol diff = " << old_sol - sol << endl;

        duals = ms->getduals();
        master_stop = clock();
        time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;

        //here loop for on the l blocks, which update the fo, solve
        columncounter = 0;
        //do a shuffle so you don't always start with the first one
        for (i = 0; i < nblocks; i++) {
            orderblocks[i] = i;
        }
        shuffle_array(orderblocks, nblocks);

        enough = 0;
        for (l_ind = 0; l_ind < nblocks && (!enough); l_ind++) {
            /////////////    CYCLE ON BLOCKS       START     //////////////////////
            l = orderblocks[l_ind];
            //cout << "l= " << l << endl;
            dimblock = pb->sizes[l];


                // Vérification : si le bloc est marqué comme "arrêté", on le saute
            if (stop[l]) {
               //cout << "Bloc " << l << " déjà traité (stop=true), on passe au suivant." << endl;
                continue;
            }

            //case addallcolumns:
            if (dimblock <= addallcols) {
                if (j == 0) {
                    master_go = clock();
                    ms->addallxp(l);
                    //ms->write("master.lp");
                    //cin.get();
                    master_stop = clock();
                    time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
                    columncounter += pow(2, dimblock) - 1;
                } // endif_addallcols
                //debug
                //cout << "block number : " << l << " addallcols: " << columncounter << endl;
                continue;
            } // endif addallcols

            duals_conv = ms->getdualsconv(l);
            Duals_matrix = ms->getdualsmatrix(l);

            sub_go = clock();
            sub->openblock(l);
            sub->setduals_conv(duals_conv);
            sub->setDuals_matrix(Duals_matrix);
            //debug
            //I write the dual costs of the master and after chg obj I write the pricing to see if he writes them equal
            //for (i = 0; i < pb->sizes[l]; i++) {
            //   for (j = 0; j <= i; j++) {
            //        cout << "duals[" << i << "][" << j << "] = " << Duals_matrix[i][j] << endl;
            //    }
            //    cout << "last dual = " << duals_conv << endl;
            //}

            //start working on pricing problem
            //prepare pricing for block l:
            //chg obj:
            sub->chgobj(l); // update the values of that block

            //debug:
            //sub->write("pricing.lp");
            //cin.get();

            //solve pricing in block l
            //before solving pricing:
            //if early stopping:
            //if sol did not improve, relax e.s. param:
            if (earlystop) {
                if (j < 300) {
                    if (sol >= old_sol) {
                        sub->setparam_intsollim(10);
                    } else {
                        sub->setparam_intsollim(1);
                    }
                }
                if (j == 300) {
                    sub->setparam_intsollim(1);
                }
            }



            //regarde la sequence cqcqc pour arrêter le quantique sur le bloc l
            auto& seq = solver_sequence[l];
            bool pattern_found = false;
            if (seq.size() >= 5) {
                int n = seq.size();
                if (seq[n-5] == 'C' && seq[n-4] == 'Q' && seq[n-3] == 'C' && seq[n-2] == 'Q' && seq[n-1] == 'C') {
                    stop_quantum[l] = true;
                }
            }




            if(stop_quantum[l]) {
                // If we have decided to stop using the quantum solver for this block, we directly call CPLEX
                sub_gosolver = clock();
                
                sub->solve_cplex(l);           
                solver_sequence[l].push_back('C');
                stats.count_C[l]++;
                if (stats.first_C_index[l] == -1){
                    stats.first_C_index[l] = solver_sequence[l].size() - 1;
                }
                cplex_solve_calls++;    // <<< ADDED: on compte un appel à CPLEX pour résoudre le pricing problem
                blocks_processed++;          // <<< ADDED: on compte un bloc traité

                

                //sub->write("pricing.lp");
                sub_stop = clock();
                time_pricing += (1.0 * (sub_stop - sub_gosolver)) / CLOCKS_PER_SEC;

                //get red cost
                red_cost = sub->getredcost(l);
                if (red_cost < -tol) {
                    cplex_upgrade++; 
                }
            } else {

                //let's see if enough is enough or more needs to be done
                sub_gosolver = clock();
            
                           
                sub->solve_qaoa();
                //sub->solve_dwave();
                solver_sequence[l].push_back('Q');
                stats.count_Q[l]++;
                stats.last_Q_index[l] = solver_sequence[l].size() - 1;
                blocks_processed++;          // <<< ADDED: on compte un bloc traité

            

                //sub->write("pricing.lp");
                //system("cat pricing.lp");
                sub_stop = clock();
                time_pricing += (1.0 * (sub_stop - sub_gosolver)) / CLOCKS_PER_SEC;

                if (!populate) {
                    //get red cost
                    red_cost = sub->getredcost(l);
                    //cout << "Reduce cost from quantum solver for block " << l << " : " << red_cost << endl;
                    //cout << "redcost " << l <<" : " << red_cost << endl;
                    //if (red_cost < -tol){system("cat pricing.lp");}
                    //cout << "Reduce cost of " << l <<" : "<< red_cost << endl;
				    //Useful verification if we use the qauntum software to do the pricing
                    if (red_cost >= 0) {
                        //cout << "Verification du coup réduit avec Cplex" << endl;
                        sub->solve_cplex(l);
                        solver_sequence[l].push_back('C');
					    red_cost = sub->getredcost(l);
                        cplex_solve_calls++;    // <<< ADDED: on compte un appel à CPLEX pour résoudre le pricing problem
                        stats.count_C[l]++;
                        if (stats.first_C_index[l] == -1){
                            stats.first_C_index[l] = solver_sequence[l].size() - 1;
                        }
                        if (red_cost < -tol) {
                            cplex_upgrade++; 
                        }else // Si le coût réduit (Cplex) est positif ou nul, on arrête de traiter ce bloc
                        { // petite tolérance numérique
                            stop[l] = true;
                            sub->closeblock(l);
                            continue; // on saute le reste du traitement pour ce bloc
                        }

                    
                        //cout << "     Coup réduit après verification : " << red_cost << endl;
                    }
                }
                
            }

            
            //cout << "red cost block: " << red_cost << endl;
            sub_stop = clock();
            time_total_pricing += (1.0 * (sub_stop - sub_go)) / CLOCKS_PER_SEC;

            if (populate && (sub->getterminate() == 0)) {
                //get number sols in the pool
                numsolns = CPXgetsolnpoolnumsolns(env, sub->lp);
                //debug
                //cout << "block number : " << l << " numsolpool: " << numsolns << endl;
                if (numsolns) columncounter++; 
                //get all the column
                for (i = 0; i < numsolns; i++) {
                    status = CPXgetsolnpoolx(env, sub->lp, i, xpool, 0, n - 1);
                    if (status) cerr << "failed to get xpool" << endl;
                    //add to master: change to the correct size
                    for (int h = 0; h < dimblock; h++) {
                        xpoolmaster[h] = xpool[(sub->getblockindices())[h]];
                    }
                    //add it:
                    master_go = clock();
                    ms->addcol(xpoolmaster, l);
                    //ms->write("master.lp");
                    //cin.get();
                    master_stop = clock();
                    time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
                } // endfor_on the pool
                //after having added all to master, empty pool
                status = CPXdelsolnpoolsolns(env, sub->lp, 0, numsolns - 1);
                if (status) cerr << "failed to delete solution pool" << endl;
            } else { // else = not populate
                //if red cost < 0 add col
                
                if (red_cost < -tol && (sub->getterminate() == 0)) {
                    //so that if terminate==1, I do not add columns
                    //cout << "la mette" << endl;
                    columncounter++;
                    sub_go = clock();
                    xp = sub->getx(l);
                    sub_stop = clock();
                    time_total_pricing += (1.0 * (sub_stop - sub_go)) / CLOCKS_PER_SEC;
                    master_go = clock();
                    ms->addcol(xp, l);

                    // only here, (not with populate) add also some other similar columns with some entries swapped
                    if (swap_param) {
                        for (int h = 0; h < dimblock; h++) {
                            xpnew = swapentries(xp, dimblock, 0.3);
                            ms->addcol(xpnew, l);
                            delete[] xpnew;
                        }
                    }
                    //ms->write("master.lp");
                    //system("cat master.lp");        
                    //cin.get();
                    master_stop = clock();
                    time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
                } // endif redcost<-tol
            } // END ELSE (NOT POPULATE)
            sub_go = clock();
            sub->closeblock(l);
            sub_stop = clock();
            time_total_pricing += (1.0 * (sub_stop - sub_go)) / CLOCKS_PER_SEC;

            if (onecol) {
                if (columncounter >= 1) enough = 1; // i.e. exit now and add only the first column
            }
        } 
        // endfor for each block
        /////////////    CYCLE ON BLOCKS       END     //////////////////////
        //ms->write("masterpoi.lp");
        //cin.get();

        cout << "Columnconter: " << columncounter << endl;
        if (columncounter == 0) { // optimality condition
            break;
        } // endifcolumncounter

        if (sub->getalert()) { // timelim reached with no solutions
            break;
        } // endifgetalert

        if (j) { // always
            clock_stop = clock();
            duration = (1.0 * (clock_stop - clock_go)) / CLOCKS_PER_SEC;
            //cout << "duration " << duration << endl;
            if (duration > TIMELIMIT) {
                break;
            } // endif
        } // endif
    } // endfor_j

    //////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////       FINE CICLO            ///////////////////////////////////////////////////////////////////
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    //cout <<"********************************  fine ciclo  *********************************************"<< endl;

    clock_stop = clock();
    duration = (1.0 * (clock_stop - clock_go)) / CLOCKS_PER_SEC;

    xopt = ms->getx();
    k += blocks_processed; // number of iterations
    cputime = duration;
    dimlast = ms->getdim();

    cout << "\n==================== HISTORIQUE DES SOLVEURS ====================\n";
    for (int l = 0; l < nblocks; ++l) {
        cout << "Bloc " << l << " : ";
        cout << "Sequence = ";
        for (char s : solver_sequence[l]) cout << s << " ";
        cout << endl;

        /*cout << "  Nb_Q = " << stats.count_Q[l]
             << ", Nb_C = " << stats.count_C[l]
            << ", Premier_C = " << (stats.first_C_index[l] == -1 ? -1 : stats.first_C_index[l])
            << ", Dernier_Q = " << (stats.last_Q_index[l] == -1 ? -1 : stats.last_Q_index[l])
             << endl;
        */
   }
    cout << "================================================================\n";



TERMINATE:

    delete ms;
    delete sub;
    delete[] xpool;
    delete[] xpoolmaster;
    delete[] orderblocks;
    if (xpnew) delete[] xpnew;

    //close the CPLEX environment
    if (env != NULL) {
        status = CPXcloseCPLEX(&env);
        if (status) {
            char errmsg[CPXMESSAGEBUFSIZE];
            fprintf(stderr, "Could not close CPLEX environment.\n");
            CPXgeterrorstring(env, status, errmsg);
            fprintf(stderr, "%s", errmsg);
        }
    }
    //////

    return stats ;

    //////////////////////////////////////////////////////////////////////////////////
} //end solveqpSD


//shuffle:
void shuffle_array(int* a, int n) { // randomly permutes indices of array of size n
    int i, j;
    int tmp;
    for (i = n - 1; i > 0; i--) {
        j = rand() % (i + 1);
        tmp = a[i];
        a[i] = a[j];
        a[j] = tmp;
    } // endfor
}

double* swapentries(double* array, int dim, double p) { // makes a copy of a binary array of dim dim where with probability p the entries are swapped
    double* out = new double[dim];
    int i;
    for (i = 0; i < dim; i++) {
        if ((rand() / RAND_MAX) <= p) {
            out[i] = 1 - array[i];
        } else {
            out[i] = array[i];
        }
    } // endfor
    return out;
}

//endfile
