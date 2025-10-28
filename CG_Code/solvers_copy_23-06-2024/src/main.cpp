/*
ok bigm come frazione della somma di tutti i coefficienti, frazione letta in ingressso
manca riscrittura del problema coi vincoli quadratici (devono esser già presenti nel file originale e non scrive nessun file)
manca gestione bigm negativo in modo migliore, scrivere newrows e poi aggiungere addcols solo quando ci sono le y.
*/

#include <iostream>
#include <cmath>
#include <string>
#include <fstream>
#include <sstream>
#include <vector>
#include <cstdlib>
#include <algorithm>
#include <ctime>
#include <iomanip> // pour gérer la précision et les moyennes

using namespace std;

#include "master.h"
#include "pricing.h"
#include "parameters.h"
#include "qinstance.h"
#include "globalvariables.h" // variables globales : sol, k, cplex_solve_calls, cplex_upgrade, etc.

int main(int argc, char** argv) {
    //ARGV list:
    //0: executable
    //1: source filename
    //2: block_file name
    //3: output filename
    //4: parameter for integer pricing (1= integer 0 = continuous)
    //5: percentage_BIGM: fraction of the bigm to be used
    //6: parameter for earlystopping the pricing (1= early stop, 0 = no early stop)
    //7: populate pricing (1 = yes, 0 = no)
    //8: max dim to generate all the possible columns (default = 0)
    //9: strategy to delete columns master: 0 = no deletion, 1 = 5its, 2 = 10its
    //10: adding all columns or only one (0 = all, 1 = only one)
    //11: swap_param
    //12: kframe
    //13: seed
    //14: optional output path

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

    // Lire le CSV existant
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
            if (!line.empty())
                lines.push_back(line);
        }
    }
    infile.close();

    // --- Exécution du problème ---
    qinstance pb(input_name, blockfile, kframe, seed);
    maxit = MAXITER;
    tol = TOL_GLOB;
    timelim = TIMELIMIT;
    pb.solve(par_pricing);

    // --- Résultats de cette exécution ---
    double new_k = k;
    double new_cplex_calls = cplex_solve_calls;
    double new_cplex_upgrade = cplex_upgrade;
    double new_dimlast = dimlast;

    bool updated = false;
    ostringstream new_csv;
    new_csv << fixed << setprecision(6);

    // Si le fichier existe déjà, vérifier si l'instance y est
    if (file_exists) {
        for (string& line : lines) {
            stringstream ss(line);
            string instance_name;
            getline(ss, instance_name, ';');

            if (instance_name == input_name) {
                updated = true;
                string token;
                vector<string> tokens;
                while (getline(ss, token, ';'))
                    tokens.push_back(token);

                // Structure : input_name;pb_density;sol;k;cplex;cplex_find;dimlast;...;nb_exec
                double pb_density = stod(tokens[0]);
                double old_sol = stod(tokens[1]);
                double old_k = stod(tokens[2]);
                double old_cplex = stod(tokens[3]);
                double old_cplex_find = stod(tokens[4]);
                double old_dimlast = stod(tokens[5]);
                int nb_exec = (tokens.size() > 11) ? stoi(tokens[11]) : 1;
                
                int new_nb_exec = nb_exec + 1;
                cout << "nb_exec: " << nb_exec << " -> " << new_nb_exec << endl;
                cout << "pb_density: " << pb_density << ", old_sol: " << old_sol << ", old_k: " << old_k << ", old_cplex: " << old_cplex<< endl;

                // Moyennes actualisées
                double avg_k = (old_k * nb_exec + new_k) / new_nb_exec;
                double avg_cplex = (old_cplex * nb_exec + new_cplex_calls) / new_nb_exec;
                double avg_upgrade = (old_cplex_find * nb_exec + new_cplex_upgrade) / new_nb_exec;
                double avg_dimlast = (old_dimlast * nb_exec + new_dimlast) / new_nb_exec;

                new_csv << input_name << ";" << pb.density << ";"
                        << sol << ";" << avg_k << ";" << avg_cplex << ";" << avg_upgrade
                        << ";" << avg_dimlast << ";" << cputime << ";" << time_master << ";"
                        << time_total_master << ";" << time_pricing << ";" << time_total_pricing
                        << ";" << new_nb_exec << endl;
            } else {
                new_csv << line << endl;
            }
        }
    }

    if (!updated) {
        // Si l’instance n’existe pas encore, on ajoute une nouvelle ligne
        if (!file_exists)
            new_csv << "input_name;pb_density;sol;k;cplex;cplex_find;dimlast;cputime;time_master;time_total_master;time_pricing;time_total_pricing;nb_exec" << endl;

        new_csv << input_name << ";" << pb.density << ";"
                << sol << ";" << new_k << ";" << new_cplex_calls << ";" << new_cplex_upgrade
                << ";" << new_dimlast << ";" << cputime << ";" << time_master << ";"
                << time_total_master << ";" << time_pricing << ";" << time_total_pricing
                << ";1" << endl;
    }

    // Réécriture du fichier complet
    ofstream writer(output_filename, ios::out);
    if (!writer.is_open()) {
        cerr << "Erreur : impossible d'ouvrir le fichier " << output_filename << endl;
        return 1;
    }

    if (!file_exists)
        writer << "input_name;pb_density;sol;k;cplex;cplex_find;dimlast;cputime;time_master;time_total_master;time_pricing;time_total_pricing;nb_exec" << endl;
    else
        writer << header << endl;

    writer << new_csv.str();
    writer.close();

    cout << "✅ Données mises à jour dans le fichier " << output_filename << endl;
    cout << "   → instance : " << input_name << endl;
    cout << "   → itérations block : " << k << endl;
    cout << "   → appels CPLEX : " << cplex_solve_calls << endl;
    cout << "   → Cplex améliore : " << cplex_upgrade << endl;
    cout << "   → dimension finale master : " << dimlast << endl;
    cout << "   → solution finale : " << sol << endl;
    cout << endl;
    return 0;
}
