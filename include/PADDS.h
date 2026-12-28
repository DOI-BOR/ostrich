/**************************************************************************************************************************************************************

The PADDS (Pareto Archived Dynamically Dimensioned Search) algorithm is a multi-objective version of the DDS algorithm (Asadzadeh and Tolson, 2009, 2013).
It was ported to OSTRICH by L. Shawn Matott from a C++ implementation of Mohammadamin Jahanpour (mjahanpo@uwaterloo.ca).

PADDS maintains an archive of non-dominated and dominated solutions. The initial solutions (user-specified and random) are solved together using the MPI
work-farming functionality provided by the Algorithm base class. Each subsequent candidate is generated from a member of the non-dominated archive and
depends on the result of the previous candidate, so the main search solves one candidate at a time. The objectives are the WSSE of each observation group.

**************************************************************************************************************************************************************/

#ifndef PADDS_ALGORITHM_H
#define PADDS_ALGORITHM_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <stdlib.h>

// Include C++ classes
#include <vector>
#include <filesystem>
#include <optional>
#include <string>
#include <iostream>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "ParameterGroup.h"
#include "ReadUtility.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"


/**************************************************************************************************************************************************************
Warm start checkpoint

The whole search is a single step, so it is checkpointed to one file, OstPaddsSearch_0.txt, which grows as the search progresses. Parallel PADDS uses the same
format and functions with its own file, OstParaPaddsSearch_0.txt.
- A pending section holds the settings, the parameters, the objectives and the archives. It is written when the search starts, and again each time it is
  resumed.
- A candidates section is written before each set of candidates is solved, and a results section after the set is solved and recorded.
- An evaluated section and a completion marker are written once the search ends.
A warm start reads the file from the top, then adds the results to the archives in order, which rebuilds the search as it was when it stopped.
**************************************************************************************************************************************************************/

// An archived solution
struct PaddsSolution {
    std::vector<double> X;                                              // Parameter set (transformed)
    std::vector<double> F;                                              // Objectives
    double Z = -999.999;                                                // Selection metric
};

// A parameter set to solve
struct PaddsCandidate {
    std::vector<double> X;                                              // Parameter set (transformed)
    std::vector<double> parentF;                                        // Objectives of the solution it was generated from, empty if there is none
};

// A set of candidates that were solved together
struct PaddsSolvedSet {
    std::vector<PaddsCandidate> candidates;                             // Candidates, in the order they were generated
    std::vector<std::vector<double>> objectives;                        // Objectives of each candidate
};

// Progress of the search held in the checkpoint file
enum class PaddsCheckpointStatus {
    Pending,                                                            // Search not finished
    Evaluated,                                                          // Search finished and recorded
    Complete                                                            // Analysis finished
};

// Contents of the checkpoint file, used to restore the search when warm starting
struct PaddsCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                         // Checkpoint file the state was read from
    PaddsCheckpointStatus status = PaddsCheckpointStatus::Pending;      // Progress of the search

    // Settings of the analysis when the checkpoint was written, compared with the input file when warm starting
    int maxIterations = 0;                                              // Maximum number of objective function evaluations
    double perturbation = 0.0;                                          // Perturbation value
    std::string selectionMetric;                                        // Selection metric, as named in the input file
    int batchSize = 0;                                                  // Number of candidates solved together (0: one at a time)

    // Parameters and objectives, in the order used by every solution
    std::vector<std::string> parameterNames;                            // Parameter names
    std::vector<double> lowerBounds;                                    // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                    // Upper bound of each parameter (transformed)
    std::vector<std::string> objectiveNames;                            // Observation group of each objective

    // State of the search at the last pending section
    int evaluations = 0;                                                // Number of evaluations finished
    int initialEvaluations = 0;                                         // Number of evaluations used by the initial solutions
    int duplicates = 0;                                                 // Number of candidates discarded as duplicates
    int dominanceFlag = 0;                                              // Dominance flag of the last candidate
    std::vector<PaddsSolution> nonDominated;                            // Non-dominated archive, in archive order
    std::vector<PaddsSolution> dominated;                               // Dominated archive, in archive order

    // Progress since the last pending section
    std::vector<PaddsSolvedSet> solvedSets;                             // Candidates with results, in the order they were solved
    std::vector<PaddsCandidate> candidates;                             // Candidates without results, being solved when the search stopped
};


class PADDS : public Algorithm {
    public:
        // Define constructors and destructors
        PADDS();
        ~PADDS(void) { DBG_PRINT("PADDS::DTOR"); Destroy(); }
        void Destroy(void);

        // Solution functions
        void Optimize(void);                                                // Function to search for the Pareto front using PADDS

        // Output functions
        void WriteStartingMetrics(void);                                    // Function to write the starting PADDS metrics
        void WriteEndingMetrics(void);                                      // Function to write the ending PADDS metrics

    protected:
        // Constructor for derived algorithms (e.g. parallel PADDS) that read their own configuration
        PADDS(bool bReadConfiguration);

        // Short names for the solutions and candidates
        using Solution = PaddsSolution;
        using Candidate = PaddsCandidate;

        // Algorithm description
        std::string m_SetupName = "PADDS";                                  // Name written to the setup section of OstOutput0.txt
        std::string m_AlgorithmName = "PADDS - Pareto Archived Dynamically Dimensioned Search"; // Name written to the algorithm metrics
        std::string m_CheckpointName = "Padds";                             // Name used in the checkpoint file name and header
        int m_BatchSize = 0;                                                // Number of candidates solved together (0: not reported)

        // Configuration variables
        int m_maxiter = 50;                                                 // Number of objective function evaluations
        double m_fraction1 = 0.2;                                           // Perturbation value
        int m_Select_metric = 3;                                            // 0: Random, 1: Crowding distance, 2: Hypervolume contribution (estimate), 3: (exact)
        std::vector<std::vector<double>> m_Init;                            // User-specified initial parameter sets (transformed)

        // Solution tracking variables
        std::vector<Solution> m_NonDom;                                     // Non-dominated solutions. New solutions are inserted at the front.
        std::vector<Solution> m_Dom;                                        // Dominated solutions. New solutions are inserted at the front.
        int m_num_dec = 0;                                                  // Number of decision variables
        int m_num_objs = 0;                                                 // Number of objectives
        int m_dominance_flag = 0;                                           // -1: the last candidate was dominated by its parent
        int m_CurIter = 0;                                                  // Number of objective function evaluations performed
        int m_InitialEvaluations = 0;                                       // Number of evaluations used by the initial solutions
        std::vector<Candidate> m_Candidates;                                // Candidates to solve next
        int m_NumDuplicates = 0;                                            // Number of candidates discarded as duplicates
        unsigned int m_seed = 0;                                            // Random seed

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the search resumed from a checkpoint
        int m_ResumedEvaluation = -1;                                       // Number of evaluations finished when the search stopped
        PaddsCheckpointStatus m_ResumedStatus = PaddsCheckpointStatus::Pending; // Status of the checkpoint the search resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish the interrupted candidates (-1: none)
        int m_ResumedCandidates = 0;                                        // Number of interrupted candidates
        bool m_bCheckpointEvaluated = false;                                // true: the checkpoint holds the final result of the search
        bool m_bCheckpointComplete = false;                                 // true: the checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Hypervolume variables
        int m_dimension = 0;
        double m_dSqrtDataNumber = 0.0;
        double m_volume = 0.0;

        // Bounds of the decision variables (transformed)
        std::vector<double> m_S_min;
        std::vector<double> m_S_max;

        // Configuration functions
        void ReadConfiguration(std::vector<std::string> blockNames, bool bReadInitParams); // Function to read the algorithm block and initial sets
        void BeginAnalysis(void);                                           // Function to validate the setup, configure the workers and start or resume

        // Start functions
        void StartAnalysis(void);                                           // Starts a new search with the initial solutions
        void RestoreCheckpoint(PaddsCheckpoint checkpoint);                 // Restores the search from a checkpoint, reconciling changes to the setup
        bool ApplyChangedBounds(void);                                      // Moves the search inside changed bounds. true if the archives changed.

        // Search steps that differ between PADDS and parallel PADDS
        virtual std::vector<Candidate> CreateInitialCandidates(void);       // Function to create the initial solutions
        virtual std::vector<Candidate> GenerateCandidates(void);            // Function to generate the next candidates from the archive
        virtual void RecordFinalArchive(void);                              // Function to record the archive at the end of the search

        // Search functions
        std::vector<double> RandomSolution(void);                           // Function to generate a uniformly random parameter set
        Solution SelectParent(void);                                        // Function to select the solution to perturb
        Solution PerturbSolution(Solution& sbest, double Pn);               // Function to generate a candidate from a selected solution
        void EvaluateCandidates(bool checkRecords);                         // Function to solve the candidates, archive and record them
        bool AddToArchives(Candidate& candidate, std::vector<double> F);    // Function to add a solved candidate to the archives

        // Solution functions
        std::vector<std::vector<double>> Evaluate(std::vector<std::vector<double>> samples); // Function to solve a set of parameter sets
        std::vector<double> ApplyParameterGroup(std::vector<double> parameters); // Function to set values into the parameter group and read them back
        void SetParameterGroup(std::vector<double> parameters);             // Function to set values into the parameter group
        int UpdateArchive(std::vector<double> X, std::vector<double> F);    // Function to add a solution to the archives
        bool IsDuplicate(std::vector<double>& F);                           // Function to check for a non-dominated solution with the same objectives
        int dominion_status(std::vector<double>& F1, std::vector<double>& F2); // 1: F1 weakly dominates F2, 2: F2 dominates F1, 0: neither
        Solution SelectFrom(void);                                          // Function to select a non-dominated solution using the selection metric
        void Calc_Z(void);                                                  // Function to compute the selection metric of the non-dominated solutions
        void SortArchive(std::vector<int>& order, int whichObj);            // Function to sort the non-dominated solutions by an objective
        double neigh_value_continuous(double s, double s_min, double s_max, double r); // Function to perturb a single decision variable

        // Hypervolume functions (Beume and Rudolph, 2006)
        double HV(int data_n, int dim_n, double* ref, double** points);
        void SortPoints(double** X, int size, int which);
        bool covers(double* cub, double* regLow);
        bool partCovers(double* cub, double* regUp);
        int containsBoundary(double* cub, double* regLow, int split);
        double getMeasure(double* regLow, double* regUp);
        int isPile(double* cub, double* regLow, double* regUp);
        double getMedian(double* bounds, int size);
        double computeTrellis(double* regLow, double* regUp, double* trellis);
        void stream(double* regionLow, double* regionUp, double** points, int npoints, int split, double cover);
        int bool_vec_to_ulong(bool* pB, int size);
        void ulong_to_bool_vec(int val, bool* pB, int size);

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        std::string CheckpointStem(void);                                   // Stem of the checkpoint file name
        std::string CheckpointHeader(void);                                 // First keyword of the checkpoint file
        std::filesystem::path CheckpointPath(void);                         // Path of the checkpoint file
        bool CheckpointsExist(void);                                        // true if a checkpoint file is in the working directory
        std::vector<std::string> ObjectiveNames(void);                      // Observation group of each objective
        bool AppendToCheckpoint(const std::string& section);                // Appends a section to the checkpoint file
        void WriteCheckpointPending(void);                                  // Writes the settings and the state of the search
        void WriteCheckpointCandidates(void);                               // Appends the candidates that are about to be solved
        void WriteCheckpointResults(const std::vector<std::vector<double>>& objectives); // Appends the objectives of the candidates
        void WriteCheckpointEvaluated(void);                                // Appends the final result of the search
        void WriteCheckpointComplete(void);                                 // Marks the checkpoint as the end of the analysis
        std::optional<PaddsCheckpoint> ReadCheckpointFile(void);            // Reads the checkpoint file

        // Output functions
        void WritePerturbationProbability(int evaluation, double Pn);       // Function to append a perturbation probability to OstPADDSPn.txt
        void WriteHeader(FILE* pFile, const char* pAfter);                  // Function to write the objective and parameter column names
        void WriteSolution(FILE* pFile, Solution& solution);                // Function to write the objectives and parameters of a solution
        void WriteArchiveRecord(int iter, double remaining);                // Function to write the non-dominated archive to the run record
        void WriteArchives(FILE* pFile);                                    // Function to write the final non-dominated and dominated archives
        const char* GetSelectionMetricString(void);                         // Function to get the description of the selection metric
};

void PADDS_Program(int argC, StringType argV[]);

#endif /* PADDS_ALGORITHM_H */
