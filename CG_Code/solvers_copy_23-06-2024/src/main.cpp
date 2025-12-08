#include <iostream>
#include <cmath>
#include <string>
#include <fstream>
#include <sstream>
#include <vector>
#include <cstdlib>
#include <algorithm>
#include <ctime>
#include <iomanip>

using namespace std;

#include "solverstats.h"
#include "master.h"
#include "pricing.h"
#include "parameters.h"
#include "qinstance.h"
#include "globalvariables.h"

int main(int argc, char** argv) {
    // --- Lecture des paramètres ---
    char* input_name;
    char* blockfile;
    char* output_name;
    int par_pricing;
    int kframe;
    int seed;
    par_write = 0;

    if (argc >= 14) {
        input_name  = argv[1];
        blockfile   = argv[2];
        output_name = argv[3];
        par_pricing = atoi(argv[4]);
        BIGM_perc   = atof(argv[5]);
        earlystop   = atoi(argv[6]);
        populate    = atoi(argv[7]);
        addallcols  = atoi(argv[8]);
        masterdel   = atoi(argv[9]);
        onecol      = atoi(argv[10]);
        swap_param  = atoi(argv[11]);
        kframe      = atoi(argv[12]);
        seed        = atoi(argv[13]);
        if (argc == 15) {
            out_path = argv[14];
            par_write = 1;
        }
    } else {
        printf("ERROR INPUT: \n lp_name \t block_name \t out_name \t par_pricing \t perc_bigm \t earlystop \t (populate \t addallcols \t masterdel \t onecol \t swap \t kframe \t seed)\n");
        exit(2);
    }

    string output_filename = output_name;

    // --- Lecture du CSV existant ---
    vector<string> lines;
    string header;
    bool file_exists = false;

    ifstream infile(output_filename);
    if (infile.good()) {
        file_exists = true;
        string line;
        bool first = true;
        while (getline(infile, line)) {
            if (first) {
                header = line;
                first = false;
                continue;
            }
            if (!line.empty()) lines.push_back(line);
        }
    }
    infile.close();

    // --- Exécution du problème ---
    qinstance pb(input_name, blockfile, kframe, seed);
    maxit = MAXITER;
    tol = TOL_GLOB;
    timelim = TIMELIMIT;

    SolverStats stats = pb.solve(par_pricing);
    int nb_blocks = stats.count_Q.size();

    // --- Résultats globaux ---
    double new_k = k;
    double new_cplex_calls = cplex_solve_calls;
    double new_cplex_upgrade = cplex_upgrade;
    double new_dimlast = dimlast;

    // --- Construction du header dynamique ---
    ostringstream header_ss;
    header_ss << "input_name;pb_density;sol;k;cplex;cplex_find;dimlast;"
              << "cputime;time_master;time_total_master;time_pricing;time_total_pricing;nb_exec";

    for (int b = 0; b < nb_blocks; ++b) {
        header_ss << ";block_" << b+1 << "_countQ";
        header_ss << ";block_" << b+1 << "_countC";
        header_ss << ";block_" << b+1 << "_firstC";
        header_ss << ";block_" << b+1 << "_lastQ";
        header_ss << ";block_" << b+1 << "_nbColumn";

    }
    header_ss << endl;
    string dynamic_header = header_ss.str();

    // --- Construction du nouveau contenu CSV ---
    bool updated = false;
    ostringstream new_csv;
    new_csv << fixed << setprecision(6);

    if (file_exists) {
        for (string& line : lines) {
            stringstream ss(line);
            string instance_name;
            getline(ss, instance_name, ';');

            if (instance_name == input_name) {
                updated = true;
                vector<string> tokens;
                string token;
                while (getline(ss, token, ';'))
                    tokens.push_back(token);

                double pb_density   = stod(tokens[0]);
                double old_sol      = stod(tokens[1]);
                double old_k        = stod(tokens[2]);
                double old_cplex    = stod(tokens[3]);
                double old_upgrade  = stod(tokens[4]);
                double old_dimlast  = stod(tokens[5]);
                int nb_exec         = stoi(tokens[11]);
                int new_nb_exec     = nb_exec + 1;

                cout << "nb_exec: " << nb_exec << " -> " << new_nb_exec << endl;
                cout << "pb_density: " << pb_density << ", old_sol: " << old_sol << ", old iterations block: " << old_k << ", old_cplex: " << old_cplex<< endl;


                // Moyennes globales
                double avg_k        = (old_k * nb_exec + new_k) / new_nb_exec;
                double avg_cplex    = (old_cplex * nb_exec + new_cplex_calls) / new_nb_exec;
                double avg_upgrade  = (old_upgrade * nb_exec + new_cplex_upgrade) / new_nb_exec;
                double avg_dimlast  = (old_dimlast * nb_exec + new_dimlast) / new_nb_exec;

                new_csv << input_name << ";" << pb.density << ";" << sol << ";"
                        << avg_k << ";" << avg_cplex << ";" << avg_upgrade << ";"
                        << avg_dimlast << ";" << cputime << ";" << time_master << ";"
                        << time_total_master << ";" << time_pricing << ";" << time_total_pricing
                        << ";" << new_nb_exec;

                // Moyennes par bloc
                int first_block_idx = 12; // colonnes fixes avant les blocs
                int old_nb_blocks = (tokens.size() - first_block_idx) / 5;

                if (old_nb_blocks == nb_blocks) {
                    for (int b = 0; b < nb_blocks; ++b) {
                        double old_Q      = stod(tokens[first_block_idx + 5*b]);
                        double old_C      = stod(tokens[first_block_idx + 5*b + 1]);
                        double old_firstC = stod(tokens[first_block_idx + 5*b + 2]);
                        double old_lastQ  = stod(tokens[first_block_idx + 5*b + 3]);
                        double old_nbCol = stod(tokens[first_block_idx + 5*b + 4]);


                        double avg_Q      = (old_Q * nb_exec + stats.count_Q[b]) / new_nb_exec;
                        double avg_C      = (old_C * nb_exec + stats.count_C[b]) / new_nb_exec;
                        double avg_firstC = (old_firstC * nb_exec + stats.first_C_index[b]) / new_nb_exec;
                        double avg_lastQ  = (old_lastQ * nb_exec + stats.last_Q_index[b]) / new_nb_exec;
                        double avg_nbCol = (old_nbCol * nb_exec + stats.nb_columm[b]) / new_nb_exec;


                        new_csv << ";" << avg_Q << ";" << avg_C << ";" << avg_firstC << ";" << avg_lastQ  << ";" << avg_nbCol;

                    }
                } else {
                    cout << "⚠️ Différence de nombre de blocs détectée : anciennes données ignorées." << endl;
                    for (int b = 0; b < nb_blocks; ++b) {
                        new_csv << ";" << stats.count_Q[b] << ";" << stats.count_C[b]
                                << ";" << stats.first_C_index[b] << ";" << stats.last_Q_index[b]<< ";" << stats.nb_columm[b];
                    }
                }

                new_csv << endl;
            } else {
                new_csv << line << endl;
            }
        }
    }

    if (!updated) {
        // Nouvelle instance → ajout d'une ligne complète
        if (!file_exists)
            new_csv << dynamic_header;

        new_csv << input_name << ";" << pb.density << ";"
                << sol << ";" << new_k << ";" << new_cplex_calls << ";" << new_cplex_upgrade
                << ";" << new_dimlast << ";" << cputime << ";" << time_master << ";"
                << time_total_master << ";" << time_pricing << ";" << time_total_pricing
                << ";1";

        for (int b = 0; b < nb_blocks; ++b) {
            new_csv << ";" << stats.count_Q[b] << ";" << stats.count_C[b]
                    << ";" << stats.first_C_index[b] << ";" << stats.last_Q_index[b] << ";" << stats.nb_columm[b];;
        }
        new_csv << endl;
    }

    // --- Écriture du fichier complet ---
    ofstream writer(output_filename, ios::out);
    if (!writer.is_open()) {
        cerr << "Erreur : impossible d'ouvrir le fichier " << output_filename << endl;
        return 1;
    } 

    if (!file_exists)
        writer << dynamic_header;
    else
        writer << header << endl;

    writer << new_csv.str();
    writer.close();

    // --- Affichage console ---
    cout << "\n=== Résumé SolverStats ===" << endl;
    for (int b = 0; b < nb_blocks; ++b) {
        cout << "Bloc " << b << " : "
             << "Q=" << stats.count_Q[b]
             << ", C=" << stats.count_C[b]
             << ", firstC=" << stats.first_C_index[b]
             << ", lastQ=" << stats.last_Q_index[b]
             << ", column add=" << stats.nb_columm[b]
             << endl;
    }

    cout << "\n✅ Données mises à jour dans " << output_filename << endl;
    cout << "   → instance : " << input_name << endl;
    cout << "   → itérations block : " << k << endl;
    cout << "   → appels CPLEX : " << cplex_solve_calls << endl;
    cout << "   → Cplex améliore : " << cplex_upgrade << endl;
    cout << "   → dimension finale master : " << dimlast << endl;
    cout << "   → solution finale : " << sol << endl;

    return 0;
}
