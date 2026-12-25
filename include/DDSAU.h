/**************************************************************************************************************************************************************

DDS for Approximation of Uncertainty (DDS-AU), as described in Tolson and Shoemaker (2008), Water Resources Research. DDS-AU performs a number of independent,
randomly initialized, short-budget DDS searches. A single parameter set is selected from each search (either the best solution, or a randomly selected
behavioral solution), and the selected parameter sets with an objective at or below the behavioral threshold approximate the parameter uncertainty.

The pre-refactor implementation ran each search with a separate DDS (or parallel DDS) algorithm object. The Algorithm base class configures and terminates the
MPI workers once per analysis, so this version performs the DDS searches within a single algorithm. Each search follows the DDS algorithm exactly. When
ParallelSearches is enabled, the searches are advanced together: one candidate from every active search is solved concurrently at each step. Otherwise, the
searches are performed one after another, and only the random initialization samples of each search are solved concurrently.

**************************************************************************************************************************************************************/

#ifndef DDSAU_ALGORITHM_H
#define DDSAU_ALGORITHM_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <stdlib.h>

// Include C++ classes
#include <filesystem>
#include <limits>
#include <optional>
#include <vector>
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

The whole analysis is a single step, so it is checkpointed to one file, OstDdsauAnalysis_0.txt, which grows as the searches progress:
- A pending section holds the settings, the parameters and the budget of each search. It is written when the analysis starts, and again each time it is resumed.
- A candidates section is written before each set of candidates is solved, and a results section after the set is solved.
- An evaluated section, which holds the solution selected from each search, and a completion marker are written once the analysis ends.
A warm start reads the file from the top and replays the results, which rebuilds every evaluation of every search.
**************************************************************************************************************************************************************/

// Progress of the analysis held in the checkpoint file
enum class DdsauCheckpointStatus {
    Pending,                                                            // Searches not finished, or solutions not yet selected
    Evaluated,                                                          // Searches finished, with their selected solutions recorded
    Complete                                                            // Analysis finished
};

// Information tracked for each independent DDS search
struct DdsauSearch {
    int budget = 0;                                                     // Number of objective function evaluations allocated to the search
    int initFunctEvals = 0;                                             // Number of random initialization samples
    bool bRevised = false;                                              // true: results were read from a previous analysis (ReviseAU)
    double Fbest = std::numeric_limits<double>::infinity();             // Objective of the current best solution
    std::vector<double> bestParams;                                     // Current best solution (transformed)
    std::vector<double> objectives;                                     // Objective of every evaluation, in order
    std::vector<std::vector<double>> parameters;                        // Parameter set of every evaluation (transformed), in order
    std::vector<int> recordEvals;                                       // Evaluation number of each improvement to the best solution
    int selected = -1;                                                  // Index of the evaluation selected to represent the search (-1: not selected)

    // Used when warm starting, to decide if the selected solution must be recorded again
    int recordedSelection = -1;                                         // Selection that was recorded before it was reset (-1: none)
    bool bRestarted = false;                                            // true: the search was added or started again by a warm start

    // Adds the result of an evaluation, accepting it as the best solution if it is no worse than the current best
    void AddResult(const std::vector<double>& alternative, double objective);

    // true if the search has used its budget
    bool IsFinished() const { return static_cast<int>(objectives.size()) >= budget; }
};

// State of the analysis rebuilt from the checkpoint file, used to restore the analysis when warm starting
struct DdsauCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                         // Checkpoint file the state was read from
    int version = 0;                                                    // Checkpoint format version
    int analysis = 0;                                                   // Analysis number, which is always zero
    DdsauCheckpointStatus status = DdsauCheckpointStatus::Pending;      // Progress of the analysis

    // Settings of the analysis when the checkpoint was written, compared with the input file when warm starting
    double perturbation = 0.0;                                          // Perturbation value
    int numSearches = 0;                                                // Number of independent searches
    int minIterations = 0;                                              // Minimum number of evaluations per search
    int maxIterations = 0;                                              // Maximum number of evaluations per search
    bool parallel = false;                                              // true: searches advanced together
    double threshold = 0.0;                                             // Behavioral threshold
    bool randomize = false;                                             // true: behavioral solutions selected at random

    // Parameters, in the order used by every candidate, with their bounds
    std::vector<std::string> parameterNames;                            // Parameter names
    std::vector<double> lowerBounds;                                    // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                    // Upper bound of each parameter (transformed)

    // State of the analysis
    int evaluations = 0;                                                // Number of evaluations finished, over all searches
    std::vector<DdsauSearch> searches;                                  // Searches. Those re-used by ReviseAU have no evaluations here.
    std::vector<std::vector<double>> candidates;                        // Candidates without results, which were being solved when the analysis stopped
    std::vector<int> owners;                                            // Search that each candidate belongs to
};


class DDSAU : public Algorithm {
    public:
        // Define constructors and destructors
        DDSAU();
        ~DDSAU(void) { DBG_PRINT("DDSAU::DTOR"); Destroy(); }
        void Destroy(void);

        // Solution functions
        void Optimize(void);                                                // Function to approximate uncertainty using DDS-AU

        // Output functions
        void WriteStartingMetrics(void);                                    // Function to write the starting DDS-AU metrics
        void WriteEndingMetrics(void);                                      // Function to write the ending DDS-AU metrics

    private:
        using Search = DdsauSearch;                                         // Information tracked for each independent DDS search

        // Configuration variables
        double m_r_val = 0.2;                                               // Perturbation value (0 < r < 1), as a fraction of the parameter range
        int m_nsols = 25;                                                   // Number of independent searches
        int m_MinIter = 30;                                                 // Minimum number of evaluations per search
        int m_MaxIter = 70;                                                 // Maximum number of evaluations per search
        bool m_bParallel = false;                                           // true: advance the searches together
        double m_fmax = 1000.00;                                            // Behavioral threshold
        bool m_bRandomize = false;                                          // true: randomly select a behavioral solution from each search
        bool m_bReviseAU = false;                                           // true: re-use the results of previously completed searches

        // Solution tracking variables
        std::vector<Search> m_Searches;                                     // Independent DDS searches
        int m_nbhvr = 0;                                                    // Number of searches whose selected solution is behavioral
        int m_CurIter = 0;                                                  // Number of objective function evaluations performed
        std::vector<std::vector<double>> m_Candidates;                      // Candidates to solve next
        std::vector<int> m_Owners;                                          // Search that each candidate belongs to

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the analysis resumed from a checkpoint
        int m_ResumedEvaluation = -1;                                       // Number of evaluations finished when the analysis stopped
        DdsauCheckpointStatus m_ResumedStatus = DdsauCheckpointStatus::Pending; // Status of the checkpoint the analysis resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish the interrupted candidates (-1: none)
        int m_ResumedCandidates = 0;                                        // Number of interrupted candidates
        bool m_bCheckpointEvaluated = false;                                // true: the checkpoint holds the selected solutions
        bool m_bCheckpointComplete = false;                                 // true: the checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Solution functions
        void ConfigureSearch(int searchIndex);                              // Function to set the budget of a search, or re-use previous results
        void GenerateCandidates(void);                                      // Function to generate the next set of candidates to solve together
        std::vector<double> GenerateCandidate(const Search& search);        // Function to generate a candidate from the best solution of a search
        void EvaluateCandidates(void);                                      // Function to solve the candidates and add the results to their searches
        void RecordSearch(int searchIndex);                                 // Function to select and record the solution of a finished search
        void SelectSolution(Search& search);                                // Function to select the solution that represents a search
        bool ReadSearch(int searchIndex);                                   // Function to read the results of a previous search (ReviseAU)
        std::vector<double> Evaluate(std::vector<std::vector<double>> samples); // Function to solve a set of parameter sets and track the best solution
        std::vector<double> CorrectParameters(std::vector<double> parameters); // Function to apply any parameter corrections
        double PerturbParam(double x_best, ParameterABC* pParam);           // Function to generate a neighboring value for a single parameter
        void SetParameterGroup(std::vector<double> parameters);             // Function to set values into the parameter group

        // Output functions
        void WriteSearch(int searchIndex);                                  // Function to write the output files of a search
        void WriteSummary(void);                                            // Function to write the OstOutputDDSAU.txt summary file
        void WriteSolutionLine(FILE* pFile, int run, double objective, std::vector<double> parameters); // Function to write an evaluation

        // Start functions
        void StartAnalysis(void);                                           // Starts a new analysis with the budget of each search
        void RestoreCheckpoint(DdsauCheckpoint checkpoint);                 // Restores the searches from a checkpoint, reconciling changes to the setup

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        static bool CheckpointsExist(void);                                 // true if a checkpoint file is in the working directory
        static std::string CheckpointFilePattern(void);                     // Name of the checkpoint file, for messages
        void WriteCheckpointPending(void);                                  // Writes the settings and the budget of each search
        void WriteCheckpointCandidates(void);                               // Appends the candidates that are about to be solved
        void WriteCheckpointResults(const std::vector<double>& objectives); // Appends the objectives of the candidates
        void WriteCheckpointEvaluated(void);                                // Appends the selected solutions
        void WriteCheckpointComplete(void);                                 // Marks the checkpoint as the end of the analysis
        static std::optional<DdsauCheckpoint> ReadCheckpointFile(const std::filesystem::path& path); // Reads a checkpoint file
};

void DDSAU_Program(int argC, StringType argV[]);

#endif /* DDSAU_ALGORITHM_H */
