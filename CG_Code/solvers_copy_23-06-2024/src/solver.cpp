#include <iostream>
using std::cout;
using std::endl;

#include "solvers.h"
#include "master.h"
#include "pricing.h"
#include "parameters.h"
#include "globalvariables.h"
#include <cmath>
#include <time.h>
#include <fstream>

#define n_els(a) (sizeof(a)/sizeof(a[0]))

void shuffle_array(int*, int n); // randomly permutes indices of array of size n
double* swapentries(double* array, int dim, double p);

SolverStats solveCPR(qinstance* pb, int par_pricing) {
    srand(0);
    int n = pb->n;
    int nblocks = pb->nblocks;
    int m = pb->m;
    int status = 0;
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

    for (i = 0; i < nblocks; i++) {
        orderblocks[i] = i;
    }

    int dimblock = 0;
    int columncounter = 0;
    int enough = 0;
    int blocks_processed = 0;

    std::vector<bool> stop(nblocks, false);
    std::vector<std::vector<char>> solver_sequence(nblocks);
    std::vector<bool> stop_quantum(nblocks, false);

    SolverStats stats;
    stats.solver_sequence.resize(nblocks);
    stats.count_Q.assign(nblocks, 0);
    stats.count_C.assign(nblocks, 0);
    stats.first_C_index.assign(nblocks, -1);
    stats.last_Q_index.assign(nblocks, -1);

    vector<double> xoptmaster;
    clock_t clock_go, clock_stop, master_go, master_stop, sub_go, sub_stop, sub_gosolver;
    double duration;

    clock_go = clock();

    // Create Cplex environment:
    CPXENVptr env = CPXopenCPLEX(&status);
    if (env == NULL) {
        char errmsg[CPXMESSAGEBUFSIZE];
        fprintf(stderr, "Could not open CPLEX environment.\n");
        CPXgeterrorstring(env, status, errmsg);
        fprintf(stderr, "%s", errmsg);
        goto TERMINATE;
    }

    CPXsetintparam(env, CPX_PARAM_THREADS, 1);

    // Define master and subprograms:
    sub = new pricing(env, pb, par_pricing);
    ms = new master(env, pb);

    ////////////////////////////////////////////////////////////////////////
    ///////////////////////           START CYCLE               ////////////
    ////////////////////////////////////////////////////////////////////////
    for (j = 0; j < maxit; j++) {
        if (j % 100 == 0) cout << "-----------  It. " << j << "  ---------------" << endl;
        cout << "sol = " << sol << endl;

        master_go = clock();
        ms->solve();
        master_stop = clock();

        time_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
        time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;

        master_go = clock();
        if (masterdel == 1 && !(j % 5)) ms->removemuzeros(0.2, 10);
        else if (masterdel == 2 && !(j % 10)) ms->removemuzeros(0.5, 10);
        else if (masterdel == 3 && !(j % 20)) ms->removeallzeros();

        old_sol = sol;
        sol = ms->getsol();
        if (j % 100 == 0) cout << "sol = " << sol << endl;

        duals = ms->getduals();
        master_stop = clock();
        time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;

        // shuffle blocks
        for (i = 0; i < nblocks; i++) orderblocks[i] = i;
        shuffle_array(orderblocks, nblocks);

        enough = 0;
        columncounter = 0;

        for (l_ind = 0; l_ind < nblocks && !enough; l_ind++) {
            l = orderblocks[l_ind];
            dimblock = pb->sizes[l];

            if (stop[l]) continue;

            if (dimblock <= addallcols) {
                if (j == 0) {
                    master_go = clock();
                    ms->addallxp(l);
                    master_stop = clock();
                    time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
                    columncounter += pow(2, dimblock) - 1;
                }
                continue;
            }

            duals_conv = ms->getdualsconv(l);
            Duals_matrix = ms->getdualsmatrix(l);

            sub_go = clock();
            sub->openblock(l);
            sub->setduals_conv(duals_conv);
            sub->setDuals_matrix(Duals_matrix);

            sub->chgobj(l);

            if (earlystop) {
                if (j < 300) sub->setparam_intsollim(sol >= old_sol ? 10 : 1);
                if (j == 300) sub->setparam_intsollim(1);
            }

            auto& seq = solver_sequence[l];
            if (seq.size() >= 5) {
                int nseq = seq.size();
                if (seq[nseq-5] == 'C' && seq[nseq-4] == 'Q' && seq[nseq-3] == 'C' &&
                    seq[nseq-2] == 'Q' && seq[nseq-1] == 'C') stop_quantum[l] = true;
            }

            sub_gosolver = clock();
            if (stop_quantum[l]) {
                sub->solve_cplex(l);
                solver_sequence[l].push_back('C');
                stats.count_C[l]++;
                if (stats.first_C_index[l] == -1) stats.first_C_index[l] = solver_sequence[l].size() - 1;
                cplex_solve_calls++;
                blocks_processed++;
                sub_stop = clock();
                time_pricing += (1.0 * (sub_stop - sub_gosolver)) / CLOCKS_PER_SEC;
                red_cost = sub->getredcost(l);
                if (red_cost < -tol) cplex_upgrade++;
            } else {

                sub->solve_dwave();
                //sub->solve_qaoa();

                solver_sequence[l].push_back('Q');
                stats.count_Q[l]++;
                stats.last_Q_index[l] = solver_sequence[l].size() - 1;
                blocks_processed++;
                sub_stop = clock();
                time_pricing += (1.0 * (sub_stop - sub_gosolver)) / CLOCKS_PER_SEC;

                red_cost = sub->getredcost(l);
                if (red_cost >= 0) {
                    sub->solve_cplex(l);
                    solver_sequence[l].push_back('C');
                    red_cost = sub->getredcost(l);
                    cplex_solve_calls++;
                    stats.count_C[l]++;
                    if (stats.first_C_index[l] == -1) stats.first_C_index[l] = solver_sequence[l].size() - 1;
                    if (red_cost >= 0) { stop[l] = true; sub->closeblock(l); continue; }
                }
            }

            sub_stop = clock();
            time_total_pricing += (1.0 * (sub_stop - sub_go)) / CLOCKS_PER_SEC;

            // ============= ADD COLUMN TO MASTER =================
            if (red_cost < -tol && (sub->getterminate() == 0)) {
                columncounter++;
                sub_go = clock();
                xp = sub->getx(l);
                sub_stop = clock();
                time_total_pricing += (1.0 * (sub_stop - sub_go)) / CLOCKS_PER_SEC;

                master_go = clock();
                ms->addcol(xp, l);

                if (swap_param) {
                    for (int h = 0; h < dimblock; h++) {
                        xpnew = swapentries(xp, dimblock, 0.3);
                        ms->addcol(xpnew, l);
                        delete[] xpnew;
                    }
                }

                master_stop = clock();
                time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
            }

            sub_go = clock();
            sub->closeblock(l);
            sub_stop = clock();
            time_total_pricing += (1.0 * (sub_stop - sub_go)) / CLOCKS_PER_SEC;

            if (onecol && columncounter >= 1) enough = 1;
        } // end blocks loop

        cout << "Columnconter: " << columncounter << endl;
        if (columncounter == 0) break;
        if (sub->getalert()) break;

        clock_stop = clock();
        duration = (1.0 * (clock_stop - clock_go)) / CLOCKS_PER_SEC;
        if (duration > TIMELIMIT) break;
    } // end iterations

    clock_stop = clock();
    duration = (1.0 * (clock_stop - clock_go)) / CLOCKS_PER_SEC;

    xopt = ms->getx();
    k += blocks_processed;
    cputime = duration;
    dimlast = ms->getdim();

    cout << "\n==================== HISTORIQUE DES SOLVEURS ====================\n";
    for (int l = 0; l < nblocks; ++l) {
        cout << "Bloc " << l << " : ";
        cout << "Sequence = ";
        for (char s : solver_sequence[l]) cout << s << " ";
        cout << endl;
    }
    cout << "================================================================\n";

TERMINATE:
    delete ms;
    delete sub;
    if (xpnew) delete[] xpnew;
    delete[] orderblocks;

    if (env != NULL) {
        status = CPXcloseCPLEX(&env);
        if (status) {
            char errmsg[CPXMESSAGEBUFSIZE];
            fprintf(stderr, "Could not close CPLEX environment.\n");
            CPXgeterrorstring(env, status, errmsg);
            fprintf(stderr, "%s", errmsg);
        }
    }

    return stats;
}

void shuffle_array(int* a, int n) {
    int i, j, tmp;
    for (i = n - 1; i > 0; i--) {
        j = rand() % (i + 1);
        tmp = a[i];
        a[i] = a[j];
        a[j] = tmp;
    }
}

double* swapentries(double* array, int dim, double p) {
    double* out = new double[dim];
    for (int i = 0; i < dim; i++) {
        if ((rand() / (double)RAND_MAX) <= p) out[i] = 1 - array[i];
        else out[i] = array[i];
    }
    return out;
}
