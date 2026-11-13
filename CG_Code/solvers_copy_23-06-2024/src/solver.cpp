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
#include <sstream>

void shuffle_array(int *, int n); // randomly permutes indices of array of size n
double *swapentries(double *array, int dim, double p);

SolverStats solveCPR(qinstance *pb, int par_pricing)
{
    srand(0);
    int n = pb->n;
    int nblocks = pb->nblocks;
    int m = pb->m;
    int status = 0;
    double old_sol = -1e20;
    double sum = 0;
    double red_cost = 0.;
    int i, j, l, l_ind, dim = 0;
    int *orderblocks = new int[nblocks];
    double *duals = NULL;
    double **Duals_matrix = NULL;
    double duals_conv = 0.;
    double *xp = NULL;
    double *xpnew = NULL;

    for (i = 0; i < nblocks; i++)
    {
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
    stats.nb_columm.assign(nblocks, 0);

    vector<double> xoptmaster;
    clock_t clock_go, clock_stop, master_go, master_stop, sub_go, sub_stop, sub_gosolver;
    double duration;

    clock_go = clock();

    // Create Cplex environment:
    CPXENVptr env = CPXopenCPLEX(&status);
    if (env == NULL)
    {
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
    for (j = 0; j < maxit; j++)
    {
        // cout << j << endl;
        if (j % 100 == 0)
            cout << "-----------  It. " << j << "  ---------------" << endl;
        cout << "sol = " << sol << endl;

        master_go = clock();
        ms->solve();
        master_stop = clock();

        time_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
        time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;

        master_go = clock();
        if (masterdel == 1 && !(j % 5))
            ms->removemuzeros(0.2, 10);
        else if (masterdel == 2 && !(j % 10))
            ms->removemuzeros(0.5, 10);
        else if (masterdel == 3 && !(j % 20))
            ms->removeallzeros();

        old_sol = sol;
        sol = ms->getsol();
        if (j % 100 == 0)
            cout << "sol = " << sol << endl;

        duals = ms->getduals();
        master_stop = clock();
        time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;

        // shuffle blocks
        for (i = 0; i < nblocks; i++)
            orderblocks[i] = i;
        shuffle_array(orderblocks, nblocks);

        enough = 0;
        columncounter = 0;

        // Calcul des blocs restants avant l'itération
        int blocks_done_this_iteration = 0;
        int blocks_remaining = 0;
        for (int b = 0; b < nblocks; b++)
        {
            if (!stop[b])
                blocks_remaining++;
        }

        for (l_ind = 0; l_ind < nblocks && !enough; l_ind++)
        {
            k++;

            l = orderblocks[l_ind];
            dimblock = pb->sizes[l];
            if (stop[l])
                continue;

            // Compteur d'affichage
            blocks_done_this_iteration++;
            // cout << "[It. " << j << "] Bloc traité : " << blocks_done_this_iteration << " / " << blocks_remaining << endl;

            if (dimblock <= addallcols)
            {
                if (j == 0)
                {
                    master_go = clock();
                    ms->addallxp(l);
                    master_stop = clock();
                    time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
                    stats.nb_columm[l] += 1; // pow(2, dimblock) - 1;
                    columncounter += 1;      // pow(2, dimblock) - 1;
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

            // ENregistre les pricing ppour test sur les algo quantiques
            if (l >= 10)
            { // J'ai mit 10 car je garde que les plus petits les autres sont trop gros pour tourner en simulation dee Grover
                std::ostringstream fname;
                fname << "src/pricing_test/pricing_" << version << "_block_" << l << "_it_" << j << ".lp";

                CPXwriteprob(env, sub->lp, fname.str().c_str(), "LP");
            }

            // ===========================
            //  Vérification du pattern CQCQC
            // ===========================

            // Vérifier si le pattern "CQCQC" apparaît dans la séquence du bloc
            std::string seq(solver_sequence[l].begin(), solver_sequence[l].end());
            if (seq.find("CQCQC") != std::string::npos)
            {
                // cout << "Pattern CQCQC détecté dans solver_sequence[" << l << "] → utilisation directe de CPLEX." << endl;

                // Résolution CPLEX immédiatement
                sub->solve_cplex(l);
                cplex_solve_calls++;
                solver_sequence[l].push_back('C');
                if (stats.first_C_index[l] == -1)
                {
                    stats.first_C_index[l] = j; // première occurrence de CPLEX
                }

                stats.count_C[l]++;

                red_cost = sub->getredcost(l);

                // cout << "CPLEX red cost (block " << l << ") : " << red_cost << endl;

                xp = sub->getx(l);
                if (red_cost < -tol && sub->getterminate() == 0)
                {
                    ms->addcol(xp, l);
                    stats.nb_columm[l]++;
                    if (l == 0)
                        cout << "+1 " << endl;

                    columncounter++;
                    cplex_upgrade++;
                }
                if (red_cost >= 0)
                    stop[l] = true;

                // On saute complètement D-Wave
                sub->closeblock(l);
                continue;
            }

            // Quantum multiple solutions
            auto quantum_solution = sub->solve_dwave(); // vector of unordered_map<string,int>
            // auto quantum_solution = sub->solve_qaoa(); // vector of unordered_map<string,int>

            solver_sequence[l].push_back('Q');
            if (stats.last_Q_index[l] == -1 || stats.last_Q_index[l] < j)
            {
                stats.last_Q_index[l] = j; // dernière occurrence de D-Wave
            }
            stats.count_Q[l]++;
            bool all_non_negative = true;
            // cout << "Number of Quantum solutions for block " << l << ": " << quantum_solution.size() << endl;
            for (auto &sol : quantum_solution)
            {
                // cout << "D-Wave solution: ";
                // for (const auto& [var, val] : sol) {
                //     cout << var << "=" << val << " ";
                // }
                // cout << "solution energy: " << sol.energy << endl;
                sub->set_solution(sol); // mettre à jour xoptpricing / xoptblock
                red_cost = sub->getredcost(l);
                if (red_cost < -tol && sub->getterminate() == 0)
                {
                    // Ajouter au master seulement si coût réduit négatif
                    columncounter++;
                    xp = sub->getx(l);
                    master_go = clock();
                    ms->addcol(xp, l);
                    stats.nb_columm[l]++;
                    master_stop = clock();
                    time_total_master += (1.0 * (master_stop - master_go)) / CLOCKS_PER_SEC;
                }
                else
                {
                    all_non_negative &= true; // pour savoir si toutes les solutions sont >= 0
                }

                all_non_negative &= (red_cost >= -tol);
            }

            // Si toutes les solutions D-Wave sont non négatives, on passe à CPLEX
            if (all_non_negative)
            {
                sub->solve_cplex(l);
                cplex_solve_calls++;
                solver_sequence[l].push_back('C');
                stats.count_C[l]++;
                if (stats.first_C_index[l] == -1)
                {
                    stats.first_C_index[l] = j; // première occurrence de CPLEX
                }
                red_cost = sub->getredcost(l);

                // cout << "CPLEX red cost (block " << l << ") : " << red_cost << endl;

                xp = sub->getx(l);
                // cout << "getterminate: " << sub->getterminate() << endl;
                if (red_cost < -tol && sub->getterminate() == 0)
                {
                    columncounter++;
                    stats.nb_columm[l]++;
                    ms->addcol(xp, l);
                    cplex_upgrade++;
                }
                master_go = clock();

                if (red_cost >= -tol)
                    stop[l] = true;
            }

            sub_stop = clock();
            time_total_pricing += (1.0 * (sub_stop - sub_go)) / CLOCKS_PER_SEC;

            sub->closeblock(l);

            // cout << "Columncounter so far : " << columncounter << endl;

            if (onecol && columncounter >= 1)
                enough = 1;
        } // end blocks loop

        cout << "Columnconter: " << columncounter << endl;
        if (columncounter == 0)
            break;
        if (sub->getalert())
            break;

        clock_stop = clock();
        duration = (1.0 * (clock_stop - clock_go)) / CLOCKS_PER_SEC;
        if (duration > TIMELIMIT)
            break;
    } // end iterations

    clock_stop = clock();
    duration = (1.0 * (clock_stop - clock_go)) / CLOCKS_PER_SEC;

    xopt = ms->getx();
    k += blocks_processed;
    cputime = duration;
    dimlast = ms->getdim();

    // cout << "\n==================== HISTORIQUE DES SOLVEURS ====================\n";
    // for (int l = 0; l < nblocks; ++l) {
    //     cout << "Bloc " << l << " : ";
    //     cout << "Sequence = ";
    //     for (char s : solver_sequence[l]) cout << s << " ";
    //     cout << endl;
    // }
    // cout << "================================================================\n";

TERMINATE:
    delete ms;
    delete sub;
    if (xpnew)
        delete[] xpnew;
    delete[] orderblocks;

    if (env != NULL)
    {
        status = CPXcloseCPLEX(&env);
        if (status)
        {
            char errmsg[CPXMESSAGEBUFSIZE];
            fprintf(stderr, "Could not close CPLEX environment.\n");
            CPXgeterrorstring(env, status, errmsg);
            fprintf(stderr, "%s", errmsg);
        }
    }

    return stats;
}

void shuffle_array(int *a, int n)
{
    int i, j, tmp;
    for (i = n - 1; i > 0; i--)
    {
        j = rand() % (i + 1);
        tmp = a[i];
        a[i] = a[j];
        a[j] = tmp;
    }
}

double *swapentries(double *array, int dim, double p)
{
    double *out = new double[dim];
    for (int i = 0; i < dim; i++)
    {
        if ((rand() / (double)RAND_MAX) <= p)
            out[i] = 1 - array[i];
        else
            out[i] = array[i];
    }
    return out;
}
