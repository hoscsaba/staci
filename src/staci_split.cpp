#include "diagnostics.h"
#include "input_config.h"
#include "JelleggorbesFojtas.h"
#include "EpanetValve.h"
#include "Cso.h"
#include <iomanip>
// #include <stdio.h>
#include <vector>
#include <sstream>
#include <memory>
#include "Staci.h"
#include "xmlParser.h"
#include <Eigen/Dense>
#include <algorithm>
#include <pagmo/algorithm.hpp>
#include <pagmo/population.hpp>
#include <pagmo/problem.hpp>
#include <limits>
#include <numeric>
#include <queue>
#include <random>

#include <igraph/igraph.h>

using Genome = std::vector<int>;

double Objective(const Genome &);

using namespace std;
using namespace Eigen;

// These global variables are coming from the datafile
string fname;
int popsize, ngen;
double pcross, pmut;
string weight_type;
string weight_type_mod;
string cut_mode = "any_link";
string balance_type = "degree";
vector<double> balance_demands;
double total_balance_demand = 0;
void CaptureBalanceDemands();
vector<int> cut_component;
vector<vector<int>> cut_adjacency;
struct BoundaryMetadata {
    string type, status;
    string diameter;
};
vector<BoundaryMetadata> model_link_metadata;
void CaptureModelLinkMetadata();
void SaveBoundaryLinks();
void BuildCutComponents();
Genome BuildValveMembership(const Genome &seeds);

unique_ptr<Staci> wds;
int n_n, n_p, n_comm;
int fcount;
double f_ce;
vector<int> pipe_idx;
VectorXd p, W;
MatrixXd A;
double sumW;

int n_c;
double Qmod;

bool info;

vector< vector<double> > jac;

void LoadMatrices(MatrixXd &A, VectorXd &W, VectorXd &p, string weight_type);

void LoadSystem(string fname);

void save_state();
void save_state(const igraph_vector_int_t *v);

void logfile_write(string msg, int debug_level);

int Mutator(Genome &c, double prob_mut, std::mt19937 &rng);
int Q_Mutator(Genome &c, double prob_mut, std::mt19937 &rng);
int D_Mutator(Genome &c, double prob_mut, std::mt19937 &rng);

void Initializer(Genome &c, std::mt19937 &rng);
void Q_Initializer(Genome &c, std::mt19937 &rng);
void D_Initializer(Genome &c, std::mt19937 &rng);
Genome BuildConnectedMembership(const Genome &seeds);

double Objective(const Genome &);
double Q_Objective(const Genome &);
double D_Objective(const Genome &);

void Optimize();
void Q_Optimize();
void D_Optimize();

void Load_Settings();

void Save_Membership(const Genome &c);
void Save_Membership2();

double GetAbsMaxCoeff(vector< vector<double> > M);

int global_debug_level;

vector<int> best;
double best_Q;
double obj_offset;

stringstream strstrm;
string logfilename;

string obj_type;
unsigned optimizer_seed = 0u;

void print(igraph_t *g);
int print_vector(const igraph_vector_t *v);
int print_matrix(const igraph_matrix_t *m);
int igraph_community_eigenvector();
void copy_to_best(const igraph_vector_int_t *v);

void PerformSensitivityAnalysis(bool is_edge_prop, string par, string fname);

vector< vector<double> > SM;
vector< vector<double> > SM_MFR;
vector< vector<double> > SM_PR;

// struct val_and_ID {
//     double val;
//     string ID;
//     // bool operator>(const val_and_ID& rhs)const { return val > rhs.val; }
//     // bool operator>=(const val_and_ID& rhs) const { return val >= rhs.val; }
//     // bool operator<(const val_and_ID& rhs) const { return val < rhs.val; }
//     // bool operator<=(const val_and_ID& rhs)const { return val <= rhs.val; }
//     // val_and_ID(double k, string s) : val(k), ID(s) {}
//     // val_and_ID() : val(0.), ID("a") {}
// };

// // Note that Staci.ccp already has a "comparison_function1()"
// bool comparison_function_val_and_ID(
//     const val_and_ID &lhs,
//     const val_and_ID &rhs ) {
//     return lhs.val > rhs.val;
// }

struct val_and_ID_and_comm {
    double val;
    string ID;
    int comm;
    bool operator>(const val_and_ID_and_comm& rhs) { return val > rhs.val; }
    bool operator>=(const val_and_ID_and_comm& rhs) { return val >= rhs.val; }
    bool operator<(const val_and_ID_and_comm& rhs) { return val < rhs.val; }
    bool operator<=(const val_and_ID_and_comm& rhs) { return val <= rhs.val; }
};

bool comparison_function2(const val_and_ID_and_comm& lhs, const val_and_ID_and_comm& rhs ) { return lhs.val > rhs.val; }

struct SplitProblem {
    std::size_t dimension;

    pagmo::vector_double fitness(const pagmo::vector_double &x) const {
        Genome genome(x.size());
        std::transform(x.begin(), x.end(), genome.begin(), [](double value) {
            return static_cast<int>(std::llround(value));
        });
        return {Objective(genome)};
    }

    std::pair<pagmo::vector_double, pagmo::vector_double> get_bounds() const {
        const double upper = n_n - 1.0;
        return {pagmo::vector_double(dimension, 0.0), pagmo::vector_double(dimension, upper)};
    }

    pagmo::vector_double::size_type get_nix() const {
        return dimension;
    }
};

class SplitSteadyStateGA {
public:
    SplitSteadyStateGA() = default;
    SplitSteadyStateGA(unsigned generations, double crossover_probability,
                       double mutation_probability, unsigned seed)
        : generations_(generations), crossover_probability_(crossover_probability),
          mutation_probability_(mutation_probability), seed_(seed) {}

    pagmo::population evolve(const pagmo::population &input) const {
        pagmo::population population(input);
        if (population.size() < 2u) {
            throw std::invalid_argument("staci_split requires a population of at least two individuals");
        }

        std::mt19937 rng(seed_);
        std::uniform_int_distribution<std::size_t> individual(0u, population.size() - 1u);
        std::bernoulli_distribution crossover(crossover_probability_);

        for (unsigned generation = 0; generation < generations_; ++generation) {
            const auto &fitnesses = population.get_f();
            auto tournament = [&]() {
                const auto first = individual(rng);
                const auto second = individual(rng);
                return fitnesses[first][0] <= fitnesses[second][0] ? first : second;
            };

            const auto parent_a = tournament();
            const auto parent_b = tournament();
            pagmo::vector_double candidate = population.get_x()[parent_a];
            if (crossover(rng)) {
                std::bernoulli_distribution take_second(0.5);
                const auto &second = population.get_x()[parent_b];
                for (std::size_t i = 0; i < candidate.size(); ++i) {
                    if (take_second(rng)) {
                        candidate[i] = second[i];
                    }
                }
            }

            Genome genome(candidate.size());
            std::transform(candidate.begin(), candidate.end(), genome.begin(), [](double value) {
                return static_cast<int>(std::llround(value));
            });
            Mutator(genome, mutation_probability_, rng);
            std::transform(genome.begin(), genome.end(), candidate.begin(), [](int value) {
                return static_cast<double>(value);
            });

            const auto candidate_fitness = population.get_problem().fitness(candidate);
            const auto &updated_fitnesses = population.get_f();
            std::size_t worst = 0u;
            for (std::size_t i = 1; i < population.size(); ++i) {
                if (updated_fitnesses[i][0] > updated_fitnesses[worst][0]) {
                    worst = i;
                }
            }
            if (candidate_fitness[0] < updated_fitnesses[worst][0]) {
                population.set_xf(worst, candidate, candidate_fitness);
            }
        }
        return population;
    }

    void set_seed(unsigned seed) { seed_ = seed; }
    void set_verbosity(unsigned verbosity) { verbosity_ = verbosity; }
    std::string get_name() const { return "STACI graph-aware steady-state GA"; }

private:
    unsigned generations_ = 1u;
    double crossover_probability_ = 0.9;
    double mutation_probability_ = 0.02;
    mutable unsigned seed_ = 0u;
    unsigned verbosity_ = 0u;
};



std::string settings_file;
int run_application(int argc, char **argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << "Usage: staci_split [--settings FILE.xml|FILE.json] [--seed N] [--diagnostics-file PATH]\n"
                  << "Default: staci_split_settings.xml, or .json if XML is absent; relative paths use the working directory.\n";
        return 0;
    }
    settings_file = input_config::settings_path(argc, argv, "staci_split_settings");

    obj_offset = 1.0;
    info = false;
    fcount = 0;

    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string_view(argv[i]) == "--seed" || std::string_view(argv[i]) == "seed") {
            optimizer_seed = static_cast<unsigned>(std::stoul(argv[++i]));
        }
    }

    // Clear logfile
    ofstream ofs(logfilename.c_str(), std::ios::out | std::ios::trunc);
    ofs.close();

    // Load settings
    Load_Settings();

    // Load system
    LoadSystem(fname);
    if (cut_mode == "valves_only") BuildCutComponents();

    // Sensitivity matrix
    if ((obj_type == "A-optimality") || (obj_type == "D-optimality"))
        best_Q = +1.e10;
    else
        best_Q = -1.e10;


    // Sensitivity matrix
    if ((obj_type == "A-optimality") || (obj_type == "D-optimality")) {
        if (weight_type == "friction_coeff") {
            PerformSensitivityAnalysis(true /*is_edge_prop*/, "friction_coeff", "sensitivity_matrix_friction_coeff.csv");
        }
        else if (weight_type == "diameter") {
            PerformSensitivityAnalysis(true/*is_edge_prop*/, "diameter", "sensitivity_matrix_diameter.csv");
        }
        else if (weight_type == "demand") {
            PerformSensitivityAnalysis(false /*is_edge_prop*/, "demand", "sensitivity_matrix_demand.csv");
        }
        else {
            cout << endl << endl << "ERROR: illegal weight_type: >" << weight_type << "<" << endl;
            diagnostics::fail_legacy(__FILE__, __LINE__);
        }
    }

    if ((obj_type == "A-optimality") || (obj_type == "D-optimality")) {
        for (const auto &pressures : wds->SM_Pressures)
            SM.push_back(pressures);

        const double maxSM = GetAbsMaxCoeff(SM);
        for (auto &row : SM)
            for (double &value : row)
                value /= maxSM;
    }

    // Number of funeval for complete enumeration
    f_ce = pow((double) n_comm, (double) n_n);

    // Load matrices
    LoadMatrices(A, W, p, weight_type);

    // let it go...
    Optimize();

    return 0;
}

void Save_Membership(const Genome &genome) {

    stringstream strstrm;
    strstrm.str("");
    strstrm << endl << "Saving membership to membership.txt...";

    FILE * pFile;

    pFile = fopen ("membership.txt", "w");
    fprintf(pFile, "n_comm  : %d :\n", n_comm);
    fprintf(pFile, "n_nodes : %d\n", n_n);
    int node_count = 0;
    vector<int> n_nonempty(n_comm, 0);
    for (int i = 0; i < n_comm; i++) {
        fprintf(pFile, "#%d; ", i);
        strstrm << endl << "comm. #" << i << ": ";
        for (int j = 0 ; j < n_n; j++) {
            if (genome.at(j) == i) {
                fprintf (pFile, "%s; ", wds->cspok.at(j)->Get_nev().c_str());
                strstrm << wds->cspok.at(j)->Get_nev().c_str() << " ";
                node_count++;
                n_nonempty.at(i) = 1;
            }
        }
        fprintf (pFile, "\n");
    }
    int sum_nonempty = 0;
    for (unsigned int i = 0; i < n_comm; i++)
        sum_nonempty += n_nonempty.at(i);

    fprintf(pFile, "non empty comm: %d\n", sum_nonempty);
    fprintf(pFile, "    empty comm: %d\n", n_comm - sum_nonempty);

    fclose (pFile);

    if (n_n != node_count)
        strstrm << " \n\n???? ERROR n_n=" << n_n << " ?= node_count=" << node_count << " WRF????\n\n";
    else
        strstrm << " done.\n";
    logfile_write(strstrm.str(), 0);

}

void Save_Membership2() {
    // GA1DArrayAlleleGenome<int> &genome = (GA1DArrayAlleleGenome<int> &) c;

    stringstream strstrm;
    strstrm.str("");
    strstrm << endl << "Saving membership to membership.txt...";

    FILE * pFile;

    pFile = fopen ("membership.txt", "w");
    fprintf(pFile, "n_comm  : %d :\n", n_comm);
    fprintf(pFile, "n_nodes : %d\n", n_n);
    int node_count = 0;
    vector<int> n_nonempty(n_comm, 0);
    for (int i = 0; i < n_comm; i++) {
        fprintf(pFile, "#%d; ", i);
        strstrm << endl << "comm. #" << i << ": ";
        for (int j = 0 ; j < n_n; j++) {
            if (best.at(j) == i) {
                fprintf (pFile, "%s; ", wds->cspok.at(j)->Get_nev().c_str());
                strstrm << wds->cspok.at(j)->Get_nev().c_str() << " ";
                node_count++;
                n_nonempty.at(i) = 1;
            }
        }
        fprintf (pFile, "\n");
    }
    int sum_nonempty = 0;
    for (unsigned int i = 0; i < n_comm; i++)
        sum_nonempty += n_nonempty.at(i);

    fprintf(pFile, "non empty comm: %d\n", sum_nonempty);
    fprintf(pFile, "    empty comm: %d\n", n_comm - sum_nonempty);

    fclose (pFile);

    if (n_n != node_count)
        strstrm << " \n\n???? ERROR n_n=" << n_n << " ?= node_count=" << node_count << " WRF????\n\n";
    else
        strstrm << " done.\n";
    logfile_write(strstrm.str(), 0);

}


double GetAbsMaxCoeff(vector< vector<double> > M) {
    double maxval = -1.;
    for (unsigned int i = 0; i < M.size(); i++) {
        for (unsigned int j = 0; j < M.at(i).size(); j++) {
            if (maxval < abs(M.at(i).at(j)))
                maxval = abs(M.at(i).at(j));
        }
    }
    return maxval;
}

void PerformSensitivityAnalysis(bool is_edge_prop, string par, string fname) {

    int debug = false;

    if (debug) {
        cout << endl << "Entering PerformSensitivityAnalysis()..." << flush;
        cin.get();
    }

    cout << endl << "Computing sensitivity matrix...";
    wds->Compute_Sensitivity_Matrix(par, 0);
    cout << endl << " ready.";

    SM_MFR = wds->SM_MassFlowRates;
    SM_PR  = wds->SM_Pressures;
    int n_edges = wds->agelemek.size();
    int n_nodes = wds->cspok.size();

    if (debug) {
        cout << endl << "SM_MFR (before rescaling):";
        for (unsigned int i = 0; i < SM_MFR.size(); i++) {
            cout << endl;
            for (unsigned int j = 0; j < SM_MFR.at(i).size(); j++) {
                printf("%+5.3e ", SM_MFR.at(i).at(j));
            }
        }

        cout << endl << "SM_PR (before rescaling):";
        for (unsigned int i = 0; i < SM_PR.size(); i++) {
            cout << endl;
            for (unsigned int j = 0; j < SM_PR.at(i).size(); j++) {
                printf("%+5.3e ", SM_PR.at(i).at(j));
            }
        }
    }

    double TINY_NUM = 1.e-5;
    double max_SM_MFR = GetAbsMaxCoeff(SM_MFR);
    if (max_SM_MFR < TINY_NUM) {
        stringstream strstrm;
        strstrm.str("");
        strstrm << endl << "WARNING! max(abs(SM_MFR))=" << max_SM_MFR;
        strstrm << ", ovewriting with " << TINY_NUM << endl;
        logfile_write(strstrm.str(), 0);
        max_SM_MFR = TINY_NUM;
    }

    double max_SM_PR  = GetAbsMaxCoeff(SM_PR);
    if (max_SM_PR < TINY_NUM) {
        stringstream strstrm;
        strstrm.str("");
        strstrm << endl << "WARNING! max(abs(SM_PR))=" << max_SM_PR;
        strstrm << ", ovewriting with " << TINY_NUM << endl;
        logfile_write(strstrm.str(), 0);
        max_SM_PR = TINY_NUM;
    }

    if (is_edge_prop) {
        for (int i = 0 ; i < n_edges; i++) {
            for (int j = 0 ; j < n_edges; j++)
                SM_MFR.at(i).at(j) /= max_SM_MFR;
            for (int j = 0 ; j < n_nodes; j++)
                SM_PR.at(i).at(j) /= max_SM_PR;
        }
    }
    else {
        for (int i = 0 ; i < n_nodes; i++) {

            for (int j = 0 ; j < n_edges; j++)
                SM_MFR.at(i).at(j) /= max_SM_MFR;
            for (int j = 0 ; j < n_nodes; j++)
                SM_PR.at(i).at(j) /= max_SM_PR;
        }
    }

    if (debug) {
        cout << endl << "SM_MFR (after rescaling):";
        for (unsigned int i = 0; i < SM_MFR.size(); i++) {
            cout << endl;
            for (unsigned int j = 0; j < SM_MFR.at(i).size(); j++) {
                printf("%+5.3e ", SM_MFR.at(i).at(j));
            }
        }

        cout << endl << "SM_PR (after rescaling):";
        for (unsigned int i = 0; i < SM_PR.size(); i++) {
            cout << endl;
            for (unsigned int j = 0; j < SM_PR.at(i).size(); j++) {
                printf("%+5.3e ", SM_PR.at(i).at(j));
            }
        }
        cin.get();
    }


    FILE * pFile;

    pFile = fopen (fname.c_str(), "w");
    fprintf(pFile, "parameter: %s\n", par.c_str());
    fprintf(pFile, "n_edges : %d\n", n_edges);
    fprintf(pFile, "n_nodes : %d\n", n_nodes);
    fprintf(pFile, "n_cols  : %d ( = n_edges + n_nodes )\n", n_edges + n_nodes);
    fprintf(pFile, "n_rows  : %d ( = n_edges )\n", n_edges);
    fprintf(pFile, "Note that these are scaled sensitivities:");
    fprintf(pFile, " max_SM_MFR = %5.3e, max_SM_PR = %5.3e\n\n", max_SM_MFR, max_SM_PR);
    fprintf(pFile, "column names; ");
    for (int j = 0 ; j < n_edges; j++)
        fprintf (pFile, "%s; ", wds->agelemek.at(j)->Get_nev().c_str());
    for (int j = 0 ; j < n_nodes; j++)
        fprintf (pFile, "%s; ", wds->cspok.at(j)->Get_nev().c_str());
    fprintf (pFile, "\n");

    if (is_edge_prop) {
        for (int i = 0 ; i < n_edges; i++) {
            fprintf(pFile, "%s @ %s; ", par.c_str(), wds->agelemek.at(i)->Get_nev().c_str());
            for (int j = 0 ; j < n_edges; j++)
                fprintf (pFile, "%+7.5e; ", SM_MFR.at(i).at(j) );
            for (int j = 0 ; j < n_nodes; j++)
                fprintf (pFile, "%+7.5e; ", SM_PR.at(i).at(j));
            fprintf (pFile, "\n");
        }
    }
    else {
        for (int i = 0 ; i < n_nodes; i++) {
            fprintf(pFile, "%s @ %s; ", par.c_str(), wds->cspok.at(i)->Get_nev().c_str());
            for (int j = 0 ; j < n_edges; j++)
                fprintf (pFile, "%+7.5e; ", SM_MFR.at(i).at(j));
            for (int j = 0 ; j < n_nodes; j++)
                fprintf (pFile, "%+7.5e; ", SM_PR.at(i).at(j));
            fprintf (pFile, "\n");
        }
    }

    // Add total sensitivities
    vector<pair<double, string> > v_edges;
    vector<pair<double, string> > v_nodes;

    // cout << "\n n_edges = " << n_edges << ", n_nodes=" << n_nodes << ", sum: " << (n_edges + n_nodes);
    // cout << "\n size of SM_MFR : " << SM_MFR.size() << " x " << SM_MFR.at(0).size();
    // cout << "\n size of SM_PR  : " << SM_PR.size() << " x " << SM_PR.at(0).size();
    // cin.get();

    if (is_edge_prop) {
        for (int i = 0 ; i < n_edges; i++) {
            double tmp = 0.;
            for (int j = 0 ; j < n_edges; j++)
                tmp += SM_MFR.at(j).at(i) * SM_MFR.at(j).at(i);
            // val_and_ID tmp2;
            // tmp2.val =  sqrt(tmp);
            // tmp2.ID =  wds->agelemek.at(i)->Get_nev();
            v_edges.push_back(pair<double, string>( sqrt(tmp), wds->agelemek.at(i)->Get_nev() ));
        }

        for (int i = 0 ; i < n_nodes; i++) {
            double tmp = 0.;
            for (int j = 0 ; j < n_edges; j++)
                tmp += SM_PR.at(j).at(i) * SM_PR.at(j).at(i);
            // val_and_ID tmp2;
            // tmp2.val =  sqrt(tmp);
            // tmp2.ID =  wds->cspok.at(i)->Get_nev();
            v_nodes.push_back(pair<double, string>( sqrt(tmp), wds->cspok.at(i)->Get_nev() ));
        }
    }
    else {
        for (int i = 0 ; i < n_edges; i++) {
            double tmp = 0.;
            for (int j = 0 ; j < n_nodes; j++)
                tmp += SM_MFR.at(j).at(i) * SM_MFR.at(j).at(i) ;
            v_edges.push_back(pair<double, string>( sqrt(tmp), wds->agelemek.at(i)->Get_nev() ));
        }
        for (int i = 0 ; i < n_nodes; i++) {
            double tmp = 0.;
            for (int j = 0 ; j < n_nodes; j++)
                tmp += SM_PR.at(j).at(i) * SM_PR.at(j).at(i) ;
            v_nodes.push_back(pair<double, string>( sqrt(tmp), wds->cspok.at(i)->Get_nev() ));
        }
    }

    // for (int k = 0 ; k < v_edges.size(); k++)
    //     cout << "\n ID = " << v_edges.at(k).ID << ", val=" <<  v_edges.at(k).val;
    // for (int k = 0 ; k < v_nodes.size(); k++)
    //     cout << "\n ID = " << v_nodes.at(k).ID << ", val=" <<  v_nodes.at(k).val;
    // cin.get();

    // fprintf (pFile, "\nColumn-wise sum of absolute values:");
    // for (int i = 0; i < n_edges; i++)
    //     fprintf(pFile, "\n %10s: %7.5e", v_edges.at(i).ID.c_str(), v_edges.at(i).val);
    // fprintf(pFile, "\n");
    // for (int i = 0; i < n_nodes; i++)
    //     fprintf(pFile, "\n %10s: %7.5e", v_nodes.at(i).ID.c_str(), v_nodes.at(i).val);

    sort(v_edges.begin(), v_edges.end());
    sort(v_nodes.begin(), v_nodes.end());

    fprintf (pFile, "\nColumn-wise L2 norm of sensitivities, after sorting:");
    for (int i = 0; i < n_edges; i++)
        fprintf(pFile, "\n %10s; %7.5e", v_edges.at(i).second.c_str(), v_edges.at(i).first);
    fprintf(pFile, "\n");
    for (int i = 0; i < n_nodes; i++)
        fprintf(pFile, "\n %10s; %7.5e", v_nodes.at(i).second.c_str(), v_nodes.at(i).first);

    fclose (pFile);

    if (debug) {
        cout << endl << "Leaving PerformSensitivityAnalysis()." << endl << flush;
        cin.get();
    }
}

void Optimize() {
    cout << endl << "RUNNING OPTMIZATION..." << endl;

    if (obj_type == "modularity") {
        Q_Optimize();
    }
    else if ((obj_type == "D-optimality") || (obj_type == "A-optimality")) {
        D_Optimize();
    }
    else {
        cout << endl << "ERROR: !!bad obj_type value: " << obj_type << " !!!" << endl << endl;
        diagnostics::fail_legacy(__FILE__, __LINE__);
    }
}

void Q_Optimize() {
    pagmo::problem problem{SplitProblem{static_cast<std::size_t>(n_comm)}};
    pagmo::population population{problem, static_cast<pagmo::population::size_type>(popsize), optimizer_seed};
    Genome initialized(static_cast<std::size_t>(n_comm));
    std::mt19937 initializer_rng(optimizer_seed);
    Q_Initializer(initialized, initializer_rng);
    pagmo::vector_double initialized_values(initialized.begin(), initialized.end());
    best_Q = -1.e10;
    population.set_x(0u, initialized_values);
    pagmo::algorithm algorithm{SplitSteadyStateGA(
        static_cast<unsigned>(ngen), pcross, pmut, optimizer_seed)};
    population = algorithm.evolve(population);
    cout << endl << "done." << endl;

    // genome = ga.statistics().bestIndividual();
    //double best_obj = Objective(genome);

    // strstrm.str("");
    // strstrm << endl << "BEST SOLUTION FOUND:" << endl;

    // for (unsigned int i = 0; i < n_n; i++)
    // strstrm << genome.gene(i) << " ";
    // strstrm << endl;
    // logfile_write(strstrm.str(), 0);

    // info = true;
    // double best_obj = Objective(genome);
    int idx;
    strstrm << endl << "Some more info:";
    strstrm << endl << "\t datafile   : " << fname;
    strstrm << endl << "\t # of nodes : " << n_n;
    strstrm << endl << "\t # of pipes : " << n_p;
    strstrm << endl << "\t D          : " << (wds->GetMinPipeDiameter(idx)) << " ... " << (wds->GetMaxPipeDiameter(idx))
            << " m";
    strstrm << endl << "\t L          : " << (wds->GetMinPipeLength(idx)) << " ... " << (wds->GetMaxPipeLength(idx)) << " m";
    strstrm << endl << "\t sum. L     : " << (wds->GetSumPipeLength()) << " m ";
    strstrm << endl << "\t max. cons. : " << (wds->GetMaxConsumption(idx)) << " kg/s = "
            << 3.6 * (wds->GetMaxConsumption(idx))
            << " m3/h" << endl;

    logfile_write(strstrm.str(), 0);

    // Save_Membership(genome);
    Save_Membership2();
    SaveBoundaryLinks();

    // Sensitivity-based node ranking is an optional post-processing step. It
    // is not meaningful for topology- or pressure-drop-weighted modularity and
    // can request unsupported pipe properties from channel-only networks.
    if (weight_type != "sensitivity") {
        return;
    }


    // Add total sensitivities
    bool is_edge_prop;

    if (weight_type_mod == "friction_coeff") {
        is_edge_prop = true;
        PerformSensitivityAnalysis(true /*is_edge_prop*/, "friction_coeff", "sensitivity_matrix_friction_coeff.csv");
    }
    else if (weight_type_mod == "diameter") {
        is_edge_prop = true;
        PerformSensitivityAnalysis(true/*is_edge_prop*/, "diameter", "sensitivity_matrix_diameter.csv");
    }
    else if (weight_type_mod == "demand") {
        is_edge_prop = false;
        PerformSensitivityAnalysis(false /*is_edge_prop*/, "demand", "sensitivity_matrix_demand.csv");
    }
    else {
        cout << endl << endl << "ERROR: illegal weight_type: >" << weight_type << "<" << endl;
        diagnostics::fail_legacy(__FILE__, __LINE__);
    }


    // vector<val_and_ID_and_comm> v_edges;
    vector<val_and_ID_and_comm> v_nodes;
    val_and_ID_and_comm s;
    // int n_edges = wds->agelemek.size();
    int n_nodes = wds->cspok.size();

    for (int i = 0 ; i < n_nodes; i++) {
        double tmp = 0.;
        for (int j = 0 ; j < SM_PR.size(); j++) {
            tmp += SM_PR.at(j).at(i) * SM_PR.at(j).at(i);
        }
        s.val = sqrt(tmp);
        s.ID = wds->cspok.at(i)->Get_nev().c_str();
        s.comm = best.at(i);//genome.gene(i);
        v_nodes.push_back(s);
    }

    sort(v_nodes.begin(), v_nodes.end(), comparison_function2);

    strstrm.str("");
    strstrm << "\n\nColumn-wise L2 norm of sensitivities, after sorting:";
    for (int i_comm = 0; i_comm < n_comm; i_comm++) {
        strstrm << "\n\nCommunity #" << i_comm;
        for (int i = 0; i < n_nodes; i++) {
            if (v_nodes.at(i).comm == i_comm)
                strstrm << endl << "\t " << v_nodes.at(i).ID.c_str() << ";\t" << v_nodes.at(i).val;
        }
    }
    logfile_write(strstrm.str(), 0);
}

void D_Optimize() {
    pagmo::problem problem{SplitProblem{static_cast<std::size_t>(n_comm)}};
    pagmo::population population{problem, static_cast<pagmo::population::size_type>(popsize), optimizer_seed};
    pagmo::algorithm algorithm{SplitSteadyStateGA(
        static_cast<unsigned>(ngen), pcross, pmut, optimizer_seed)};
    population = algorithm.evolve(population);
    cout << endl << "done." << endl;

    // genome = ga.statistics().bestIndividual();

    strstrm.str("");
    // strstrm << endl << "BEST SOLUTION FOUND:" << endl;

    vector<int> best_sorted;
    // for (unsigned int i = 0; i < n_comm; i++)
    // best_sorted.push_back(best.at(i));
    // best_sorted.push_back(genome.gene(i));
    sort(best_sorted.begin(), best_sorted.begin() + best_sorted.size());

    // strstrm << endl << endl;
    // for (unsigned int i = 0; i < n_comm; i++) {
    // strstrm << "\t" << best.at(i) << endl;
    // strstrm << "\t" << wds->cspok.at(best.at(i))->Get_nev();
// }
// strstrm << "\tNode #" << genome.gene(i) << " is " << wds->cspok.at(genome.gene(i))->Get_nev() << endl;
    logfile_write(strstrm.str(), 0);

// info = true;
// GA1DArrayAlleleGenome<int> tmp = (GA1DArrayAlleleGenome<int> &) c;
// double best_obj = Objective(genome);

    strstrm.str("");
    int idx;
    strstrm << endl << "Some more info:";
    strstrm << endl << "\t datafile   : " << fname;
    strstrm << endl << "\t # of nodes : " << n_n;
    strstrm << endl << "\t # of pipes : " << n_p;
    strstrm << endl << "\t D          : " << (wds->GetMinPipeDiameter(idx)) << " ... " << (wds->GetMaxPipeDiameter(idx)) << " m";
    strstrm << endl << "\t L          : " << (wds->GetMinPipeLength(idx)) << " ... " << (wds->GetMaxPipeLength(idx)) << " m";
    strstrm << endl << "\t sum. L     : " << (wds->GetSumPipeLength()) << " m ";
    strstrm << endl << "\t max. cons. : " << (wds->GetMaxConsumption(idx)) << " kg/s = " << 3.6 * (wds->GetMaxConsumption(idx)) << " m3/h" << endl;

    logfile_write(strstrm.str(), 0);

// Save_Membership(genome);

}

#if 0 // Historical GAlib operators retained temporarily for algorithm comparison.
void Initializer(GAGenome & c) {
    if (obj_type == "modularity") {
        Q_Initializer(c);
    }
    else if ((obj_type == "D-optimality") || (obj_type == "A-optimality")) {
        D_Initializer(c);
    }
    else {
        cout << endl << "ERROR: !!bad obj_type value: " << obj_type << " !!!" << endl << endl;
        diagnostics::fail_legacy(__FILE__, __LINE__);
    }
}

void Q_Initializer(GAGenome & c) {
    GA1DArrayAlleleGenome<int> &child = (GA1DArrayAlleleGenome<int> &) c;

    bool ini_info = false;

    if (n_comm == 2) {
        igraph_community_eigenvector();
        for (int i = 0; i < n_n; i++)
            child.gene(i, best.at(i));
        if (ini_info) {
            strstrm.str();
            strstrm << endl << endl << "igraph_Initializer with c_comm=" << n_comm << "):" << endl;
            for (int i = 0; i < child.length(); i++)
                strstrm << child.gene(i) << " ";
            logfile_write(strstrm.str(), 0);
        }
    }
    else {
        int wmax = n_comm - 1;
        int wmin = 0;
        for (int i = 0; i < n_n; i++)
            child.gene(i, wmin + (rand() % (int)(wmax - wmin + 1)));
        if (ini_info) {
            strstrm.str();
            strstrm << endl << endl << "Random initializer with c_comm=" << n_comm << "):" << endl;
            for (int i = 0; i < n_n; i++)
                strstrm << child.gene(i) << " ";
            logfile_write(strstrm.str(), 0);
        }
    }
}

void D_Initializer(GAGenome & c) {
    GA1DArrayAlleleGenome<int> &child = (GA1DArrayAlleleGenome<int> &) c;

    int wmax = n_n - 1;
    int wmin = 0;
    int tmp;
    vector<int> already_used;
    for (int i = 0; i < n_comm; i++) {
        if (already_used.size() > 0) {
            // cout << endl << "already_used: ";
            // for (int k = 0; k < already_used.size(); k++)
            // cout << already_used.at(k) << " ";
            bool is_ok = false;
            // for (int k = 0; k < 100; k++) {
            while (!is_ok) {
                tmp = wmin + (rand() % (int)(wmax - wmin + 1));
                // cout << endl << "\t tmp=" << tmp;
                is_ok = true;
                for (unsigned int j = 0; j < already_used.size(); j++) {
                    if (already_used.at(j) == tmp) {
                        is_ok = false;
                        // cout << " = already_used(" << j << ")";
                        // cin.get();
                    }
                }
                // cin.get();
            }
        }
        else {
            tmp = wmin + (rand() % (int)(wmax - wmin + 1));
        }

        already_used.push_back(tmp);
        child.gene(i, tmp);
        // cout<<endl<<" --- "<<tmp;
    }

    // strstrm.str();
    // strstrm << endl << "Random initializer with c_comm=" << n_comm << ": ";
    // for (int i = 0; i < child.size(); i++)
    //     strstrm << child.gene(i) << " ";
    // // cin.get();

    logfile_write(strstrm.str(), 0);

}


int Mutator(GAGenome & c, float prob_mut) {
    if (obj_type == "modularity") {
        Q_Mutator(c, prob_mut);
    }
    else if ((obj_type == "D-optimality") || (obj_type == "A-optimality")) {
        D_Mutator(c, prob_mut);
    }
    else {
        cout << endl << "ERROR: !!bad obj_type value: " << obj_type << " !!!" << endl << endl;
        diagnostics::fail_legacy(__FILE__, __LINE__);

    }
}

int Q_Mutator(GAGenome & c, float prob_mut) {
    GA1DArrayAlleleGenome<int> &child = (GA1DArrayAlleleGenome<int> &) c;

    // Copy of child
    vector<int> copy_of_child(child.size());
    for (unsigned int i = 0; i < child.size(); i++)
        copy_of_child.at(i) = child.gene(i);

    bool mut_info = false;
    info = mut_info;
    int mut_round = 0;
    bool next_round = true;
    double obj_before = 0., obj_after = 1.;
    int nMut = 0;

    if (prob_mut <= 0.0) return (0);

    if (mut_info) {
        cout << endl << endl << "MUTATION:" << endl << endl << "Initial gene:" << flush;
        // cin.get();
    }

    int wmax = 10;
    int wmin = 0;
    int walk_steps_max = wmin + (rand() % (int)(wmax - wmin + 1));
    // cout<<endl<<"walk_steps_max:"<<walk_steps_max;

    obj_before = Objective(child);
    while (next_round && (mut_round < 10)) {
        if (mut_info)
            cout << endl << endl << "ROUND " << mut_round;

        int n_c = 0;
        vector<bool> cut_idx(n_n, false);
        vector<int> cut_pair(n_n, 0);
        for (unsigned int i = 0; i < n_p; i++) {
            int idx_n1 = wds->agelemek.at(pipe_idx.at(i))->Get_Cspe_Index();
            int idx_n2 = wds->agelemek.at(pipe_idx.at(i))->Get_Cspv_Index();

            if (child.gene(idx_n1) != child.gene(idx_n2)) {
                n_c++;
                cut_idx.at(idx_n1) = true;
                cut_idx.at(idx_n2) = true;
                cut_pair.at(idx_n1) = idx_n2;
                cut_pair.at(idx_n2) = idx_n1;
                if (mut_info) {
                    cout << endl << "\tCut: " << idx_n1 << "(" << child.gene(idx_n1);
                    cout << ") --x-- " << idx_n2 << "(" << child.gene(idx_n2) << ")";
                }
            }
        }
        if (mut_info)
            cout << endl;

        for (unsigned int i = 0; i < n_n; i++) {
            if (cut_idx.at(i)) {
                if (GAFlipCoin(0.5)) {
                    int idx_from = i;
                    int idx_to   = cut_pair.at(idx_from);
                    int other_node_community = child.gene(idx_from);
                    cut_idx.at(i) = false;
                    cut_idx.at(cut_pair.at(i)) = false;

                    child.gene(idx_to, other_node_community);
                    if (mut_info) {
                        cout << endl << "edge from node # " << idx_from << " to node # " << idx_to << " : 2. node moved to comm." << other_node_community;
                    }

                    for (int walk_steps = 0; walk_steps < walk_steps_max; walk_steps++) {
                        // Now try to find a pipe connected to node_to NOT terminating at node_from
                        bool found = false;
                        for (int i = 0; i < pipe_idx.size(); i++) {
                            int idx_n1 = wds->agelemek.at(pipe_idx.at(i))->Get_Cspe_Index();
                            int idx_n2 = wds->agelemek.at(pipe_idx.at(i))->Get_Cspv_Index();
                            if ((idx_n1 == idx_to) && (idx_n2 != idx_from)) {
                                if (mut_info) {
                                    cout << endl << "\t" << wds->agelemek.at(pipe_idx.at(i))->Get_nev() << ": " << idx_n1 << " <-- " << idx_n2;
                                }
                                found = true;
                                idx_from = idx_n1;
                                idx_to = idx_n2;

                                break;
                            }
                            if ((idx_n2 == idx_to) && (idx_n1 != idx_from)) {
                                if (mut_info) {
                                    cout << endl << "\t" << wds->agelemek.at(pipe_idx.at(i))->Get_nev() << ": " << idx_n1 << " --> " << idx_n2;
                                }
                                found = true;
                                idx_from = idx_n2;
                                idx_to = idx_n1;

                                break;
                            }
                        }
                        if (found) {
                            child.gene(idx_to, other_node_community);
                            if (mut_info) {
                                cout << endl << "edge from node # " << idx_from << " to node # " << idx_to << " : 2. node moved to comm." << other_node_community;
                            }
                            nMut++;
                        }
                        else {
                            if (mut_info) {
                                cout << endl << "No appropriate edge was found, stopping.";
                                break;
                            }
                        }
                    } if (mut_info) {
                        cin.get();
                    }
                }
            }
        }
        if (mut_info)
            cout << endl;

        obj_after = Objective(child);

        if (obj_after > obj_before) {
            next_round = true;
            mut_round++;
            obj_before = obj_after;
            for (unsigned int i = 0; i < child.size(); i++)
                copy_of_child.at(i) = child.gene(i);
        }
        else {
            next_round = false;
            for (unsigned int i = 0; i < child.size(); i++)
                child.gene(i, copy_of_child.at(i));
        }
    }
    info = false;

    // if no improvement was made, switch to "normal" mutation
    if ((mut_round == 0) || (nMut == 0)) {
        nMut = 0;
        for (int i = 0; i < child.length(); i++) {
            if (GAFlipCoin(prob_mut)) {
                child.gene(i, child.alleleset().allele());
                nMut++;
            }
        }
        if (mut_info)
            cout << endl << endl << "Done with FlipCoin mutation, nMut=" << nMut << endl;
    }

    if (mut_info) {
        cout << endl << "Leaving Q_Mutator()..." << endl;
        cin.get();
    }
    return ((int)nMut);
}

int D_Mutator(GAGenome & c, float prob_mut) {
    GA1DArrayAlleleGenome<int> &child = (GA1DArrayAlleleGenome<int> &) c;

    bool mut_info = false;
    int nMut = 0;

    if (prob_mut <= 0.0) return (0);

    if (mut_info) {
        cout << endl << endl << "MUTATION:" << endl << endl << "Initial gene: ";
        for (int i = 0; i < n_comm; i++)
            cout << " " << child.gene(i);
        // cin.get();
    }

    for (int i = 0; i < child.length(); i++) {
        if (GAFlipCoin(prob_mut)) {
            child.gene(i, child.alleleset().allele());
            nMut++;
        }
    }

    if (mut_info) {
        cout <<  endl << "After mutation:" << flush;
        for (int i = 0; i < n_comm; i++)
            cout << " " << child.gene(i);
        cout << endl << "Leaving M_Mutator()..." << endl;
        // cin.get();
    }

    return ((int)nMut);
}


#endif

void Initializer(Genome &c, std::mt19937 &rng) {
    if (obj_type == "modularity") {
        Q_Initializer(c, rng);
    } else {
        D_Initializer(c, rng);
    }
}

void Q_Initializer(Genome &child, std::mt19937 &rng) {
    vector<vector<int>> adjacency(static_cast<std::size_t>(n_n));
    for (int index : pipe_idx) {
        const int first = wds->agelemek.at(index)->Get_Cspe_Index();
        const int second = wds->agelemek.at(index)->Get_Cspv_Index();
        if (first >= 0 && second >= 0) {
            adjacency.at(first).push_back(second);
            adjacency.at(second).push_back(first);
        }
    }

    std::uniform_int_distribution<int> random_node(0, n_n - 1);
    child.at(0) = random_node(rng);
    for (std::size_t next_seed = 1; next_seed < child.size(); ++next_seed) {
        vector<int> distances(static_cast<std::size_t>(n_n), -1);
        queue<int> frontier;
        for (std::size_t i = 0; i < next_seed; ++i) {
            distances.at(child.at(i)) = 0;
            frontier.push(child.at(i));
        }
        while (!frontier.empty()) {
            const int node = frontier.front();
            frontier.pop();
            for (int neighbour : adjacency.at(node)) {
                if (distances.at(neighbour) < 0) {
                    distances.at(neighbour) = distances.at(node) + 1;
                    frontier.push(neighbour);
                }
            }
        }
        child.at(next_seed) = static_cast<int>(std::distance(
            distances.begin(), max_element(distances.begin(), distances.end())));
    }
}

void D_Initializer(Genome &child, std::mt19937 &rng) {
    vector<int> nodes(static_cast<std::size_t>(n_n));
    std::iota(nodes.begin(), nodes.end(), 0);
    std::shuffle(nodes.begin(), nodes.end(), rng);
    std::copy_n(nodes.begin(), child.size(), child.begin());
}

int Mutator(Genome &child, double prob_mut, std::mt19937 &rng) {
    return obj_type == "modularity"
        ? Q_Mutator(child, prob_mut, rng)
        : D_Mutator(child, prob_mut, rng);
}

int Q_Mutator(Genome &child, double prob_mut, std::mt19937 &rng) {
    std::bernoulli_distribution mutate(prob_mut);
    std::uniform_int_distribution<int> random_node(0, n_n - 1);
    int mutations = 0;
    for (int &seed : child) {
        if (!mutate(rng)) {
            continue;
        }
        vector<int> neighbours;
        for (int index : pipe_idx) {
            const int first = wds->agelemek.at(index)->Get_Cspe_Index();
            const int second = wds->agelemek.at(index)->Get_Cspv_Index();
            if (first == seed && second >= 0) {
                neighbours.push_back(second);
            } else if (second == seed && first >= 0) {
                neighbours.push_back(first);
            }
        }
        if (neighbours.empty()) {
            seed = random_node(rng);
        } else {
            std::uniform_int_distribution<std::size_t> neighbour(0u, neighbours.size() - 1u);
            seed = neighbours.at(neighbour(rng));
        }
        ++mutations;
    }

    vector<bool> used(static_cast<std::size_t>(n_n), false);
    for (int &seed : child) {
        while (seed < 0 || seed >= n_n || used.at(seed)) {
            seed = random_node(rng);
            ++mutations;
        }
        used.at(seed) = true;
    }
    return mutations;
}

// Contract every non-valve link. A component is indivisible, even when a
// closed pipe, pump or a parallel pipe bypasses a valve. Valve status does not
// change the physical graph: this chooses closure boundaries, not supply zones.
// Snapshot input states before initialization/solving can change valve states.
void CaptureBalanceDemands() {
    balance_demands.clear();
    total_balance_demand = 0;
    for (auto *node : wds->cspok) {
        double demand = 0;
        const auto &components = node->GetEpanetDemandComponents();
        if (components.empty()) {
            demand = max(0.0, node->Get_dprop("demand") / 3600.0);
        } else {
            const bool override_primary = any_of(components.begin(), components.end(),
                [](const EpanetDemandComponent &c) { return !c.primary; });
            for (const auto &component : components) {
                if (override_primary && component.primary) continue;
                // Injection is not consumption. Patterns are deliberately excluded.
                demand += max(0.0, component.base_demand_m3s * node->GetEpanetDemandMultiplier());
            }
        }
        if (!isfinite(demand))
            throw diagnostics::Error("SPLIT.DEMAND_BALANCE", "Non-finite base consumption: " + node->Get_nev());
        balance_demands.push_back(demand);
        total_balance_demand += demand;
    }
    if (!isfinite(total_balance_demand) || total_balance_demand <= 0)
        throw diagnostics::Error("SPLIT.DEMAND_BALANCE",
            "Demand balancing requires a positive total base consumption.");
}

void CaptureModelLinkMetadata() {
    model_link_metadata.clear();
    for (auto *edge : wds->agelemek) {
        BoundaryMetadata data;
        data.type = string(edge->GetType());
        data.status = edge->Is_enabled() ? "OPEN" : "CLOSED";
        double diameter = 0;
        if (auto *pipe = dynamic_cast<Cso *>(edge)) {
            data.type = "PIPE";
            diameter = pipe->Get_dprop("diameter");
            if (pipe->IsCheckValve() && pipe->Is_enabled()) data.status = "CV";
        } else if (auto *valve = dynamic_cast<JelleggorbesFojtas *>(edge)) {
            auto *control = dynamic_cast<EpanetValve *>(edge);
            data.type = control ? control->valve_type() :
                valve->HasEpanetTcvMetadata() ? "TCV" : "THROTTLE_VALVE";
            diameter = sqrt(4 * edge->Get_Aref() / 3.14159265358979323846);
            if (control || valve->HasEpanetTcvMetadata()) {
                // Automatic valves start OPEN as a numerical warm start. The
                // model state is ACTIVE unless an explicit status fixes it.
                auto status = control && !control->fixed_status() &&
                    string(control->valve_type()) != "GPV"
                    ? EpanetTcvStatus::Active : valve->GetEpanetTcvStatus();
                data.status = status == EpanetTcvStatus::Closed ? "CLOSED" :
                    status == EpanetTcvStatus::Open ? "OPEN" : "ACTIVE";
            }
        } else if (data.type == "Szivattyu") data.type = "PUMP";
        if (diameter > 0) {
            ostringstream value; value << setprecision(15) << diameter;
            data.diameter = value.str();
        }
        model_link_metadata.push_back(data);
    }
}

static string BoundaryCsv(const string &value) {
    string result = "\"";
    for (char c : value) { if (c == '"') result += '"'; result += c; }
    return result + "\"";
}

void SaveBoundaryLinks() {
    ofstream output("boundary_links.csv", ios::trunc);
    if (!output) throw diagnostics::Error("SPLIT.OUTPUT", "Cannot write boundary_links.csv.");
    output << "link_id,link_type,start_node,end_node,start_dma,end_dma,diameter_m,model_status\n";
    for (int index : pipe_idx) {
        auto *edge = wds->agelemek.at(index);
        int a = edge->Get_Cspe_Index(), b = edge->Get_Cspv_Index();
        if (a < 0 || b < 0 || best.at(a) == best.at(b)) continue;
        const auto &data = model_link_metadata.at(index);
        output << BoundaryCsv(edge->Get_nev()) << ',' << BoundaryCsv(data.type) << ','
               << BoundaryCsv(edge->Get_Cspe_Nev()) << ',' << BoundaryCsv(edge->Get_Cspv_Nev()) << ','
               << best.at(a) << ',' << best.at(b) << ',' << data.diameter << ',' << data.status << '\n';
    }
    output.close();
    if (!output) throw diagnostics::Error("SPLIT.OUTPUT", "Failed writing boundary_links.csv.");
    logfile_write("\nSaved DMA boundary links to boundary_links.csv.\n", 0);
}

void BuildCutComponents() {
    vector<vector<int>> fixed(n_n);
    for (int index : pipe_idx) {
        auto *edge = wds->agelemek.at(index);
        const int a = edge->Get_Cspe_Index(), b = edge->Get_Cspv_Index();
        if (a < 0 || b < 0) continue;
        if (dynamic_cast<JelleggorbesFojtas *>(edge) == nullptr) {
            fixed[a].push_back(b); fixed[b].push_back(a);
        }
    }
    cut_component.assign(n_n, -1);
    int count = 0;
    for (int node = 0; node < n_n; ++node) {
        if (cut_component[node] >= 0) continue;
        queue<int> todo; todo.push(node); cut_component[node] = count;
        while (!todo.empty()) {
            int current = todo.front(); todo.pop();
            for (int next : fixed[current]) if (cut_component[next] < 0) {
                cut_component[next] = count; todo.push(next);
            }
        }
        ++count;
    }
    if (n_comm < 1 || n_comm > count)
        throw diagnostics::Error("SPLIT.CUT_INFEASIBLE",
            "Cannot form " + to_string(n_comm) + " communities by closing valves: only " +
            to_string(count) + " indivisible non-valve components exist.");
    cut_adjacency.assign(count, {});
    for (int index : pipe_idx) {
        auto *edge = wds->agelemek.at(index);
        int a = edge->Get_Cspe_Index(), b = edge->Get_Cspv_Index();
        if (a < 0 || b < 0) continue;
        a = cut_component[a]; b = cut_component[b];
        if (a != b) { cut_adjacency[a].push_back(b); cut_adjacency[b].push_back(a); }
    }
    vector<bool> seen(count, false); queue<int> todo; todo.push(0); seen[0] = true;
    while (!todo.empty()) {
        int current = todo.front(); todo.pop();
        for (int next : cut_adjacency[current]) if (!seen[next]) {
            seen[next] = true; todo.push(next);
        }
    }
    if (find(seen.begin(), seen.end(), false) != seen.end())
        throw diagnostics::Error("SPLIT.CUT_INFEASIBLE", "Valve-only partitioning requires a connected physical graph.");
    logfile_write("\nValve-only boundaries: " + to_string(count) + " indivisible non-valve components.\n", 0);
}

Genome BuildValveMembership(const Genome &seeds) {
    Genome component_membership(cut_adjacency.size(), -1);
    queue<int> frontier;
    // Repair duplicate seeds at component level, guaranteeing nonempty zones.
    for (int community = 0; community < n_comm; ++community) {
        int node = seeds.at(community);
        int component = node >= 0 && node < n_n ? cut_component[node] : -1;
        if (component < 0 || component_membership[component] >= 0)
            component = static_cast<int>(find(component_membership.begin(), component_membership.end(), -1) - component_membership.begin());
        component_membership.at(component) = community;
        frontier.push(component);
    }
    while (!frontier.empty()) {
        int current = frontier.front(); frontier.pop();
        for (int next : cut_adjacency[current]) if (component_membership[next] < 0) {
            component_membership[next] = component_membership[current]; frontier.push(next);
        }
    }
    Genome membership(n_n);
    for (int node = 0; node < n_n; ++node) membership[node] = component_membership[cut_component[node]];
    return membership;
}

Genome BuildConnectedMembership(const Genome &raw_seeds) {
    if (raw_seeds.size() != static_cast<std::size_t>(n_comm)) {
        throw invalid_argument("The modularity genome must contain one seed per segment");
    }

    if (cut_mode == "valves_only") return BuildValveMembership(raw_seeds);

    Genome seeds = raw_seeds;
    vector<bool> used(static_cast<std::size_t>(n_n), false);
    for (std::size_t community = 0; community < seeds.size(); ++community) {
        int &seed = seeds.at(community);
        if (seed < 0 || seed >= n_n || used.at(seed)) {
            seed = -1;
            for (int candidate = 0; candidate < n_n; ++candidate) {
                if (!used.at(candidate)) {
                    seed = candidate;
                    break;
                }
            }
        }
        if (seed < 0) {
            throw runtime_error("Cannot select unique segment seeds");
        }
        used.at(seed) = true;
    }

    vector<vector<int>> adjacency(static_cast<std::size_t>(n_n));
    for (int index : pipe_idx) {
        const int first = wds->agelemek.at(index)->Get_Cspe_Index();
        const int second = wds->agelemek.at(index)->Get_Cspv_Index();
        if (first >= 0 && second >= 0) {
            adjacency.at(first).push_back(second);
            adjacency.at(second).push_back(first);
        }
    }

    Genome membership(static_cast<std::size_t>(n_n), -1);
    queue<int> frontier;
    for (int community = 0; community < n_comm; ++community) {
        membership.at(seeds.at(community)) = community;
        frontier.push(seeds.at(community));
    }
    while (!frontier.empty()) {
        const int node = frontier.front();
        frontier.pop();
        for (int neighbour : adjacency.at(node)) {
            if (membership.at(neighbour) < 0) {
                membership.at(neighbour) = membership.at(node);
                frontier.push(neighbour);
            }
        }
    }
    if (any_of(membership.begin(), membership.end(), [](int value) { return value < 0; })) {
        throw runtime_error("The network is disconnected; connected segment assignment is impossible");
    }
    return membership;
}

int D_Mutator(Genome &child, double prob_mut, std::mt19937 &rng) {
    if (prob_mut <= 0.0) {
        return 0;
    }
    std::bernoulli_distribution mutate(prob_mut);
    std::uniform_int_distribution<int> node(0, n_n - 1);
    int mutations = 0;
    for (int &gene : child) {
        if (mutate(rng)) {
            gene = node(rng);
            ++mutations;
        }
    }

    vector<bool> used(static_cast<std::size_t>(n_n), false);
    for (int &gene : child) {
        if (!used.at(gene)) {
            used.at(gene) = true;
            continue;
        }
        vector<int> available;
        for (int candidate = 0; candidate < n_n; ++candidate) {
            if (!used.at(candidate)) {
                available.push_back(candidate);
            }
        }
        std::uniform_int_distribution<std::size_t> replacement(0u, available.size() - 1u);
        gene = available.at(replacement(rng));
        used.at(gene) = true;
        ++mutations;
    }
    return mutations;
}

void save_state() {
    for (int i = 0; i < n_n; i++) {
        wds->cspok.at(i)->Set_dprop("concentration", best.at(i));
    }
    // Community membership is a node property. Older Agelem implementations
    // silently accepted "concentration" for every link, while the modern
    // capability-based interface correctly rejects it for unsupported links.
}

double Objective(const Genome &c) {
    if (obj_type == "modularity") {
        return -Q_Objective(BuildConnectedMembership(c));
    }
    else if ((obj_type == "D-optimality") || (obj_type == "A-optimality")) {
        return D_Objective(c);
    }
    else {
        cout << endl << "ERROR: !!bad obj_type value: " << obj_type << " !!!" << endl << endl;
        diagnostics::fail_legacy(__FILE__, __LINE__);

    }
    return std::numeric_limits<double>::infinity();
}

double D_Objective(const Genome &genome) {

    fcount++;
    bool obj_info = false;

    vector<int> tmp(n_comm);
    for (int i = 0; i < n_comm; i++)
        tmp.at(i) = genome.at(i);

    bool is_same_gene = false;
    for (int i = 0; i < tmp.size(); i++) {
        for (int j = 0; j < tmp.size(); j++) {
            if ((genome.at(i) == genome.at(j)) && (i != j))
                is_same_gene = true;
        }
    }

    if (obj_info) {
        cout << endl << "gene:";
        for (int i = 0; i < n_comm; i++)
            cout << " " << genome.at(i);
        cout << endl;


        cout << endl << "SM:" << endl;
        for (int i = 0; i < SM.size(); i++) {
            for (int j = 0; j < SM.at(i).size(); j++) {
                printf("%+5.3f ", SM.at(i).at(j));
            }
            cout << endl;
        }
    }

    // vector< vector<double> > SM_tr(SM.at(0).size(),SM.size());
    MatrixXd jacT(SM.size(), n_comm);
    for (int i = 0; i < n_comm; i++) {
        int col = genome.at(i);
        for (int j = 0; j < SM.size(); j++) {
            jacT(j, i) = SM.at(j).at(col);
        }
    }
    MatrixXd jac = jacT.transpose();

    int m = jac.rows(); // number of rows
    int n = jac.cols(); // numer of columns
    bool is_det_nil = false;

    double Q;
    //if (obj_type == "A-optimality") {
    double TINY_NUM = 1.e-8;
    double det;
    if (!is_same_gene) {
        MatrixXd Ainv, Cov;
        if (m > n) { // Overdetermined problem
            //OLD: Cur = jac.transpose() * jac;
            MatrixXd tmp = jac.transpose() * jac;
            det = tmp.determinant();
            if (det > TINY_NUM) {
                Ainv = (tmp).inverse() * jac.transpose() ;
                Cov = Ainv * Ainv.transpose();
            }
            else
                is_det_nil = true;
        }

        else { // Underdetermined problem
            // OLD: Cur = jac * jac.transpose();
            MatrixXd tmp = jac * jac.transpose();
            det = tmp.determinant();
            if (det > TINY_NUM) {
                Ainv = jac.transpose() * (tmp).inverse();
                Cov = Ainv * Ainv.transpose();
            }
            else
                is_det_nil = true;
        }


        if (!is_det_nil) {
            Q = 0.;
            if (obj_type == "A-optimality") {
                int ll = Cov.row(0).size();
                for (unsigned int i = 0; i < ll; i++) {
                    Q += sqrt(Cov(i, i));
                    /*printf("\n \t i=%d, Cov(.,.)=%5.3f, sqrt(.)=%5.3f, Q=%5.3f",i,Cov(i, i),sqrt(Cov(i, i)),Q);*/
                }
                Q /= n_comm;
            }
            else { // D-optimality
                // The issue here is that the Cov matrix includes rows and cols with 0, which spoils the determinant.
                // Hence, use SVD only and use the non-SV eigs.
                EigenSolver<MatrixXd> es(Cov, false);
                vector<double> eigs_real(es.eigenvalues().size());
                vector<double> eigs_imag(es.eigenvalues().size());
                for (int i = 0; i < es.eigenvalues().size(); i++) {
                    eigs_real.at(i) = abs(es.eigenvalues()[i].real());
                }
                /*std::sort(eigs.begin(), eigs.begin()+eigs.size());*/

                if (obj_info) {
                    cout << endl << "Eigenvalues:" << es.eigenvalues();
                }
                double eig_TOL = eigs_real.at(0) / 1000;
                Q = 1.;
                for (unsigned int i = 0; i < es.eigenvalues().size(); i++)
                    if (fabs(eigs_real.at(i)) > eig_TOL)
                        Q *= fabs(eigs_real.at(i));
                Q = pow(Q, 1. / (double)n_comm);
                //Q = Cov.determinant();
                //Q = pow(Q, 1. / 2. / (double)n_comm);
            }
            if (obj_info) {
                if (m > n)
                    cout << endl << "jac.transpose() * jac = " << endl << jac.transpose() * jac << endl;
                else
                    cout << endl << "jac * jac.transpose() = " << endl << jac * jac.transpose() << endl;
                cout << endl << "Cov=" << endl << Cov;
                //cout << endl << "Tr(J^T*J)=" << Ainv.trace() << ", Q=" << Q << endl;
            }
        }
        else {
            Q = 1.e5;
            if (obj_info) {
                cout << endl << "jac=" << endl << jac << endl;
                if (m > n)
                    cout << endl << "det(J^T*J)=" << det << " < " << TINY_NUM << endl;
                else
                    cout << endl << "det(J*J^T)=" << det << " < " << TINY_NUM << endl;

            }
        }
        if (obj_info)
            cout << endl << "--> Q=" << Q << endl;
    }
    else {
        if (obj_info) {
            cout << endl << "Same gene found, Q=1.e5" << endl;
        }
        Q = 1.e5;
    }

    if (obj_info)
        cin.get();

    bool add_info = false;

    if (Q < best_Q) {
        add_info = true;
        best = tmp;
        best_Q = Q;
    }
    if ((fcount % 1000) == 0)
        add_info = true;

    if ((add_info) || (info)) {
        strstrm.str("");
        strstrm << endl << "best : ";
        for (int i = 0; i < n_comm; i++)
            strstrm << best.at(i) << " ";
        strstrm << " = ";
        for (int i = 0; i < n_comm; i++)
            strstrm << wds->cspok.at(best.at(i))->Get_nev() << " ";

        if (fcount < 1000)
            strstrm << endl << "fcount : " << fcount << " (" << ((double) fcount) / f_ce * 100. << " % of compl. enum.)";
        else if (fcount < 1e6)
            strstrm << endl << "fcount : " << ((double) fcount) / 1000. << "k (" << ((double) fcount) / f_ce * 100. << " % of compl. enum.)";
        else
            strstrm << endl << "fcount : " << ((double) fcount) / 1000000. << "M (" << ((double) fcount) / f_ce * 100.
                    << " % of compl. enum.)";
        strstrm << endl << "obj    : " << Q << endl << "----------------------------------------------------";
        logfile_write(strstrm.str(), 0);
    }


    return Q;

}

double Q_Objective(const Genome &genome) {

    fcount++;

    // Extract genome to more convenient form
    vector<int> tmp(n_n);
    vector<int> empty_comm(n_comm, 0);
    for (int i = 0; i < n_n; i++) {
        tmp.at(i) = genome.at(i);
        for (int j = 0; j < n_comm; j++) {
            if (j == tmp.at(i))
                empty_comm.at(j) = 1;
        }
    }

    int sum_nonempty = 0;
    for (int j = 0; j < n_comm; j++)
        sum_nonempty += empty_comm.at(j);

    // Compute number of cuts
    n_c = 0;
    for (unsigned int i = 0; i < n_p; i++) {
        int idx_n1 = wds->agelemek.at(pipe_idx.at(i))->Get_Cspe_Index();
        int idx_n2 = wds->agelemek.at(pipe_idx.at(i))->Get_Cspv_Index();

        if (genome.at(idx_n1) != genome.at(idx_n2))
            n_c++;
    }

    // Balance either graph strength or positive base consumption per DMA.
    Qmod = 0.;
    double Qtmp;
    for (int m = 0; m < n_comm; m++) {
        Qtmp = 0.;
        for (int i = 0; i < n_n; i++) {
            if (genome.at(i) == m) {
                Qtmp += balance_type == "demand" ? balance_demands.at(i) : p(i);
            }
        }
        const double share = balance_type == "demand"
            ? Qtmp / total_balance_demand : Qtmp / 2. / sumW;
        Qmod += share * share;
    }

    double Q = 1. - ((double) n_c / (double) n_p) - Qmod;

    if ((Q > best_Q) || (info)) {
        best = tmp;
        best_Q = Q;

        save_state();

        strstrm.str("");
        strstrm << endl << "Gene:" << endl;
        for (int i = 0; i < n_n; i++)
            strstrm << best.at(i) << " ";

        if (fcount < 1000)
            strstrm << endl << "fcount  : " << fcount << " (" << ((double) fcount) / f_ce * 100.
                    << " % of compl. enum.)";
        if (fcount < 1e6)
            strstrm << endl << "fcount  : " << ((double) fcount) / 1000. << "k (" << ((double) fcount) / f_ce * 100.
                    << " % of compl. enum.)";
        else
            strstrm << endl << "fcount  : " << ((double) fcount) / 1000000. << "M (" << ((double) fcount) / f_ce * 100.
                    << " % of compl. enum.)";
        strstrm << endl << "n_c/np  : " << ((double) n_c / (double) n_p) << " (=n_c/np with n_c = " << n_c << ", np = "
                << n_p
                << ")";
        strstrm << endl << "empty c.: " << n_comm - sum_nonempty;
        strstrm << endl << "Qmod    : " << Qmod;
        strstrm << endl << "Q       : " << Q << endl << "----------------------------------------------------";
        logfile_write(strstrm.str(), 0);

    }

    return (obj_offset + Q);

}

void LoadMatrices(MatrixXd & A, VectorXd & W, VectorXd & p, string weight_type) {

    A = MatrixXd::Zero(n_n, n_n);
    MatrixXd Apn = MatrixXd::Zero(n_p, n_n);
    MatrixXd abs_Apn = MatrixXd::Zero(n_p, n_n);
    VectorXd k = VectorXd::Zero(n_n);
    p = VectorXd::Zero(n_n);
    W = VectorXd::Zero(n_p);

    // Topological incidence matrix
    for (unsigned int j = 0; j < n_p; j++) {
        int idx_n1 = wds->agelemek.at(pipe_idx.at(j))->Get_Cspe_Index();
        int idx_n2 = wds->agelemek.at(pipe_idx.at(j))->Get_Cspv_Index();
        Apn(j, idx_n1)++;
        Apn(j, idx_n2)--;
        abs_Apn(j, idx_n1)++;
        abs_Apn(j, idx_n2)++;
    }

    A = Apn.transpose() * Apn;
    for (unsigned i = 0; i < n_n; i++) {
        A(i, i) = 0;
        for (unsigned int j = 0; j < n_n; j++) {
            if (A(i, j) != 0) {
                A(i, j) = 1.;
                // k(i)++;
            }
        }
    }

    if (0 == strcmp(weight_type.c_str(), "topology")) {
        for (unsigned int i = 0; i < W.size(); i++)
            W(i) = 1;
    }

    if (0 == strcmp(weight_type.c_str(), "dp")) {
        double dp, dp_max = -1., weight_min = 1.e-5;
        for (unsigned int i = 0; i < W.size(); i++) {
            // dp = wds->agelemek.at(pipe_idx.at(i))->Get_dprop("mass_flow_rate");
            dp = wds->agelemek.at(pipe_idx.at(i))->Get_dprop("headloss");
            // dp = wds->agelemek.at(pipe_idx.at(i))->Get_dprop("length");
            W(i) = abs(dp);
            if (W(i) > dp_max)
                dp_max = W(i);
            //cout<<endl<<wds->agelemek.at(pipe_idx.at(i))->Get_nev()<<" dp="<<dp;
        }
        for (unsigned int i = 0; i < W.size(); i++) {
            W(i) /= dp_max;
            if (W(i) < weight_min)
                W(i) = weight_min;
            // cout<<endl<<wds->agelemek.at(pipe_idx.at(i))->Get_nev()<<" weight="<<W(i);
        }
    }

    if (0 == strcmp(weight_type.c_str(), "sensitivity")) {
        // Add total sensitivities
        bool is_edge_prop;

        if (weight_type_mod == "friction_coeff") {
            is_edge_prop = true;
            PerformSensitivityAnalysis(true /*is_edge_prop*/, "friction_coeff", "sensitivity_matrix_friction_coeff.csv");
        }
        else if (weight_type_mod == "diameter") {
            is_edge_prop = true;
            PerformSensitivityAnalysis(true/*is_edge_prop*/, "diameter", "sensitivity_matrix_diameter.csv");
        }
        else if (weight_type_mod == "demand") {
            is_edge_prop = false;
            PerformSensitivityAnalysis(false /*is_edge_prop*/, "demand", "sensitivity_matrix_demand.csv");
        }
        else {
            cout << endl << endl << "ERROR: illegal weight_type: >" << weight_type << "<" << endl;
            diagnostics::fail_legacy(__FILE__, __LINE__);
        }
        vector<double> node_weights;
        int n_nodes = wds->cspok.size();
        for (int i = 0 ; i < n_nodes; i++) {
            double tmp = 0.;
            for (int j = 0 ; j < SM_PR.size(); j++) {
                tmp += SM_PR.at(j).at(i) * SM_PR.at(j).at(i);
            }
            node_weights.push_back(sqrt(tmp));
        }
        for (unsigned int i = 0; i < W.size(); i++) {
            int idx_n1 = wds->agelemek.at(i)->Get_Cspe_Index();
            int idx_n2 = wds->agelemek.at(i)->Get_Cspv_Index();
            double w1, w2;
            if (idx_n1 < 0)
                w1 = 0;
            else
                w1 = node_weights.at(idx_n1);
            if (idx_n2 < 0)
                w2 = 0;
            else
                w2 = node_weights.at(idx_n2);
            W(i) = (w1 + w2) / 2.;
            // cout << endl << wds->agelemek.at(i)->Get_nev() << ": ";
            // cout << "idx_n1:" << idx_n1 << ", w1=" << w1 << " ---> ";
            // cout << "idx_n2:" << idx_n2 << ", w2=" << w2;
        }
    }
    // cin.get();
    // Final computations
    p = abs_Apn.transpose() * W;
    sumW = W.sum();

}

void LoadSystem(string fname) {

    const bool topology_only = obj_type == "modularity" && weight_type == "topology";
    wds = make_unique<Staci>(fname, topology_only,
        topology_only ? Staci::LoadPurpose::Topology : Staci::LoadPurpose::Hydraulics);
    wds->build_system();
    CaptureModelLinkMetadata();
    if (balance_type == "demand") CaptureBalanceDemands();
    if (topology_only) {
        logfile_write("\nTopology-only partition: all physical links, including closed pipes/valves; "
                      "no hydraulic solve. Membership does not imply hydraulic supply.\n", 0);
    } else {
        wds->ini();
        if (!wds->solve_system())
            throw diagnostics::Error("SPLIT.HYDRAULICS",
                "Partition weights require a converged hydraulic solution.",
                diagnostics::calculation_error);
    }

    n_n = wds->cspok.size();

    for (unsigned int i = 0; i < wds->agelemek.size(); i++) {
        bool add_this = true;
        const string_view type = wds->agelemek.at(i)->GetType();
        // cout<<endl<<"i = "<<i<<", type : "<<type<<", ID : "<<wds->agelemek.at(i)->Get_nev();

        if (type == "Vegakna")
            add_this = false;
        if (type == "KonstNyomas")
            add_this = false;

        if (add_this) {
            pipe_idx.push_back(i);
            //cout<<" added.";
        }
    }
    n_p = pipe_idx.size();

}

void logfile_write(string msg, int debug_level) {
    if (global_debug_level >= debug_level) {
        ofstream logfile;
        logfile.open(logfilename.c_str(), ios::app);
        logfile << msg;
        logfile.close();
        cout << msg;
    }
}

void Load_Settings() {

    input_config::Settings settings(settings_file);
    global_debug_level = settings.integer("global_debug_level");
    n_comm = settings.integer("n_comm");
    weight_type = settings.text("weight_type");
    weight_type_mod = settings.text("weight_type_mod");
    fname = settings.text("fname");
    logfilename = settings.text("logfilename");
    obj_type = settings.text("obj_type");
    balance_type = settings.contains("balance_type") ? settings.text("balance_type") : "degree";
    if (balance_type != "degree" && balance_type != "demand")
        input_config::fail(settings_file, "balance_type must be degree or demand.");
    if (balance_type == "demand" && obj_type != "modularity")
        input_config::fail(settings_file, "demand balance requires the modularity partition objective.");
    cut_mode = settings.contains("cut_mode") ? settings.text("cut_mode") : "any_link";
    if (cut_mode != "any_link" && cut_mode != "valves_only")
        input_config::fail(settings_file, "cut_mode must be any_link or valves_only.");
    if (cut_mode == "valves_only" && obj_type != "modularity")
        input_config::fail(settings_file, "valves_only requires the modularity partition objective.");

    popsize = settings.integer("popsize");
    ngen = settings.integer("ngen");
    pmut = settings.real("pmut");
    pcross = settings.real("pcross");

    stringstream msg;
    msg.str("");
    msg << "\n================================ ";
    msg << "\n        STACI SPLIT";
    msg << "\n================================\n";
    msg << "Settings:" << endl << endl;
    msg << "\t global_debug_level     : " << global_debug_level << endl;
    msg << "\t n_comm                 : " << n_comm << endl;
    msg << "\t balance_type           : " << balance_type << endl;
    msg << "\t cut_mode               : " << cut_mode << endl;
    msg << "\t obj_type               : " << obj_type << endl;
    msg << "\t weight_type            : " << weight_type << endl;
    msg << "\t weight_type_mod        : " << weight_type_mod << " (used to allocate nodes in communities)" << endl;

    bool is_weight_ok = false;
    if (obj_type == "modularity") {
        if ( (weight_type == "topology") || (weight_type == "dp") || (weight_type == "sensitivity")) {
            // msg << " (ok)" << endl;
            is_weight_ok = true;
        }
    }

    if ((obj_type == "A-optimality") || (obj_type == "D-optimality")) {
        if (  (weight_type == "friction_coeff") || (weight_type == "demand") || (weight_type == "diameter")) {
            // msg << " (ok)" << endl;
            is_weight_ok = true;
        }
    }

    if (!is_weight_ok) {
        if (obj_type == "modularity") {
            cout << endl << "ERROR in Load_Settings() unknown weight_type >" << weight_type << "<";
            cout << endl << "obj_type = " << obj_type << " -> possible weigths: topology, dp, sensitivity";
            cout << endl << "Exiting..." << endl;
            diagnostics::fail_legacy(__FILE__, __LINE__);
        }
        else if ((obj_type == "A-optimality") || (obj_type == "D-optimality")) {
            cout << endl << "ERROR in Load_Settings() unknown weight_type >" << weight_type << "<";
            cout << endl << "obj_type = " << obj_type << " -> possible weigths: friction_coeff, diameter, demand";
            cout << "Exiting..." << endl;
            diagnostics::fail_legacy(__FILE__, __LINE__);
        }
        else {
            cout << endl << "ERROR in Load_Settings() unknown obj_type >" << obj_type << "<";
            cout << endl << "obj_type = " << obj_type << " -> possible weigths: modularity, A-optimality, D-optimality";
            cout << endl << "Exiting..." << endl;
            diagnostics::fail_legacy(__FILE__, __LINE__);
        }
    }

    msg << "\t fname                  : " << fname << endl;
    msg << "\t logfilename            : " << logfilename << endl << endl;
    msg << "\t popsize : " << popsize << endl;
    msg << "\t ngen    : " << ngen << endl;
    msg << "\t pmut    : " << pmut << endl;
    msg << "\t pcross  : " << pcross << endl << endl;

    logfile_write(msg.str(), 0);
}

void print(igraph_t *g) {
    igraph_vector_int_t el;
    long int i, j, n;
    char ch = igraph_is_directed(g) ? '>' : '-';

    igraph_vector_int_init(&el, 0);
    igraph_get_edgelist(g, &el, 0);
    n = igraph_ecount(g);

    for (i = 0, j = 0; i < n; i++, j += 2) {
        printf("%ld --%c %ld: %ld\n",
               (long)VECTOR(el)[j], ch, (long)VECTOR(el)[j + 1], (long)EAN(g, "weight", i));
    }
    printf("\n");

    igraph_vector_int_destroy(&el);
}

int print_vector(const igraph_vector_t *v) {
    long int i, n = igraph_vector_size(v);
    for (i = 0; i < n; i++) {
        printf("%.2g", (double)VECTOR(*v)[i]);
        if (i != n - 1) { printf(" "); }
    }
    printf("\n");
    return 0;
}

int print_matrix(const igraph_matrix_t *m) {
    long int i, j, nrow = igraph_matrix_nrow(m), ncol = igraph_matrix_ncol(m);
    for (i = 0; i < nrow; i++) {
        for (j = 0; j < ncol; j++) {
            printf("%.2g", (double)MATRIX(*m, i, j));
            if (j != ncol - 1) { printf(" "); }
        }
        printf("\n");
    }
    return 0;
}

int igraph_community_eigenvector() {

    igraph_t g;
    igraph_matrix_t mat;
    long int i, j;

    igraph_matrix_init(&mat, n_n, n_n);
    for (i = 0; i < n_n; i++) {
        for (j = 0; j < n_n; j++) {
            MATRIX(mat, i, j) = (double) A(i, j);
        }
    }

    igraph_set_attribute_table(&igraph_cattribute_table);

    // igraph_weighted_adjacency(&g, &mat, IGRAPH_ADJ_UNDIRECTED,0,1);
    igraph_adjacency(&g, &mat, IGRAPH_ADJ_UNDIRECTED, IGRAPH_NO_LOOPS);

    //igraph_t g;
    igraph_matrix_int_t merges;
    igraph_vector_int_t membership;
    igraph_vector_t x;
    igraph_arpack_options_t options;

    igraph_matrix_int_init(&merges, 0, 0);
    igraph_vector_int_init(&membership, 0);
    igraph_vector_init(&x, 0);
    igraph_arpack_options_init(&options);

// weights
    igraph_vector_t modularity, weights;
    igraph_vector_init(&modularity, 0);
    igraph_vector_init(&weights, 0);
    igraph_vector_resize(&weights, igraph_ecount(&g));

    // cout<<endl<<"igraph_ecount(&g)="<<igraph_ecount(&g)<<", W="<<W.size();
    // cin.get();
    // long int n=igraph_vector_size(weights);
    for (i = 0; i < n_p; i++)
        VECTOR(weights)[i] = W(i);

//============== EIGENVECTORS =========================

    igraph_community_leading_eigenvector(&g, &weights, &merges,
                                         &membership, n_comm - 1,
                                         &options, /*modularity=*/ 0,
                                         /*start=*/ 0, /*eigenvalues=*/ 0,
                                         /*eigenvectors=*/ 0, /*history=*/ 0,
                                         /*callback=*/ 0,
                                         /*callback_extra=*/ 0);

// ============== GREEDY =========================

    // igraph_community_fastgreedy(&g, &weights, &merges, &modularity, &membership);

// ============== MULTILEVEL =========================

    // igraph_matrix_t memberships;
    // igraph_matrix_init(&memberships,0,0);
    // igraph_community_multilevel(&g, &weights, &membership, &memberships, &modularity);

// ============== OPTIMAL =========================
// igraph_real_t modularity2;
//     igraph_community_optimal_modularity(&g, &modularity2, &membership, &weights);

// ============== RANDOM WALK =========================

// igraph_community_walktrap(&g, &weights, 50, &merges, &modularity,  &membership);

// ============== EDGE BETWEENNESS =========================
// igraph_vector_t edges, eb;
//  igraph_vector_init(&edges, 0);
//  igraph_vector_init(&eb, 0);
// igraph_community_edge_betweenness(&g, &edges, &eb, 0 /*merges */,
//                    0 /*bridges */, /*modularity=*/ 0,
//                    &membership,
//                    IGRAPH_UNDIRECTED,
//                    &weights);

//============== END =========================

    // print_matrix(&merges);
    // print_vector(&membership);
    // save_state(&membership);
    copy_to_best(&membership);

    igraph_vector_destroy(&x);
    igraph_vector_int_destroy(&membership);
    igraph_matrix_int_destroy(&merges);
    igraph_destroy(&g);

    return 0;
}

void copy_to_best(const igraph_vector_int_t *v) {
    long int length = igraph_vector_int_size(v);
    best.clear();
    for (int i = 0; i < length; i++)
        best.push_back( (int) VECTOR(*v)[i]);
}

void save_state(const igraph_vector_int_t *v) {
    for (int i = 0; i < n_n; i++) {
        wds->cspok.at(i)->Set_dprop("concentration", (double)VECTOR(*v)[i]);
    }

    for (int i = 0; i < wds->agelemek.size(); i++) {
        int idx_n1 = wds->agelemek.at(i)->Get_Cspe_Index();
        int idx_n2 = wds->agelemek.at(i)->Get_Cspv_Index();
        if (idx_n1 < 0)
            idx_n1 = idx_n2;
        if (idx_n2 < 0)
            idx_n2 = idx_n1;
        double comm1 = (double)VECTOR(*v)[idx_n1];
        double comm2 = (double)VECTOR(*v)[idx_n2];
        double comm = (comm1 + comm2) / 2.;
        // cout<<endl<<"edge #"<<i<<": "<<wds->agelemek.at(i)->Get_nev()<<", community # "<<comm;
        wds->agelemek.at(i)->Set_dprop("concentration", comm);
    }

    wds->save_mod_prop_all_elements("concentration");
}

int main(int argc, char **argv) {
    return diagnostics::run("staci_split", argc, argv, run_application);
}
