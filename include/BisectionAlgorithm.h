/**************************************************************************************************************************************************************

The Bisection algorithm optimizes one parameter at a time via simple bisection (a coordinate-descent style search). For each parameter, the algorithm 
subdivides the parameter's bounded range into quadrants, evaluates the objective function at the resulting quadrant boundaries, and repeatedly discards 
the quadrant(s) least likely to contain the optimum. Parameters are processed one at a time (holding all other parameters fixed at their current best 
values) and the full cycle through all parameters is repeated for a configurable number of outer iterations, with a random perturbation of parameter 
values in between the first and second outer iterations onward.

**************************************************************************************************************************************************************/

#ifndef BISECTION_ALGORITHM_H
#define BISECTION_ALGORITHM_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <time.h>
#include <stdlib.h>

// Include C++ classes
#include <filesystem>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <vector>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "ParameterGroup.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"


/**************************************************************************************************************************************************************
Warm start checkpoint

The search is checkpointed to one file per outer iteration, OstBisIteration_<i>.txt. Iteration 0 solves the initial parameter values.
- A pending section holds the setup and the state at the start of the iteration.
- A results section is added after each batch of points is solved.
- An evaluated section is added once the iteration is finished and recorded, and a completion marker once the analysis ends.
The points of an iteration follow from its starting state and the results so far. A warm start therefore repeats the steps of an interrupted iteration with the
saved results, which leads to the first batch that was not solved.
**************************************************************************************************************************************************************/

// Progress of the iteration held in a checkpoint file
enum class BisCheckpointStatus {
    Pending,                                                                // Iteration started, but not finished
    Evaluated,                                                              // Iteration finished and recorded
    Complete                                                                // Analysis finished after this iteration
};

// Points that are solved together, with their objectives
struct BisBatch {
    std::vector<std::vector<double>> points;                                // Parameter values of each point (transformed)
    std::vector<double> objectives;                                         // Objective of each point
};

// Setup of the analysis when the checkpoint was written, compared with the input file when warm starting
struct BisSetup {
    // Settings
    int maxOuter = 0;                                                       // Number of outer iterations
    int maxInner = 0;                                                       // Number of inner iterations, used by every parameter of this iteration
    double convergenceValue = 0.0;                                          // Convergence value

    // Parameters, in the order used by every point, with their bounds
    std::vector<std::string> parameterNames;                                // Parameter names
    std::vector<double> lowerBounds;                                        // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                        // Upper bound of each parameter (transformed)
};

// State of the search carried from one outer iteration to the next
struct BisState {
    bool searchParameters = false;                                          // true: every parameter is searched; false: only the best solution is solved
    bool bestSolved = false;                                                // false: the best solution still has to be solved
    int evaluations = 0;                                                    // Number of points solved
    long long randomNumbers = 0;                                            // Random numbers used to choose starting points
    double bestObjective = std::numeric_limits<double>::infinity();         // Objective of the best solution
    std::vector<double> bestAlternative;                                    // Best solution
    std::vector<double> currentValues;                                      // Parameter values the search starts from
};

// Contents of a checkpoint file, used to restore the search when warm starting
struct BisCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                             // Checkpoint file the search was read from
    int version = 0;                                                        // Checkpoint format version
    int iteration = 0;                                                      // Outer iteration
    BisCheckpointStatus status = BisCheckpointStatus::Pending;              // Progress of the iteration

    // Setup, state and results
    BisSetup setup;                                                         // Setup of the analysis
    BisState state;                                                         // State at the start of the iteration, or at its end once it is evaluated
    std::vector<BisBatch> batches;                                          // Batches solved in the iteration
};


class BisectionAlgorithm : public Algorithm {
   public:
        // Define constructors and destructors
        BisectionAlgorithm();
        ~BisectionAlgorithm(void){ DBG_PRINT("BisectionAlgorithm::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist(void);                                // true if checkpoint files are in the working directory
        static std::string CheckpointFilePattern(void);                    // Pattern of the checkpoint file names, for messages

        // Solution functions
        void Optimize(void);                                               // Function to optimize a solution using bisection
        void Calibrate(void);                                              // Function to solve least squares fitting using bisection

        // Output functions
        void WriteStartingMetrics(void);                                   // Function to write the starting Bisection metrics
        void WriteEndingMetrics(void);                                     // Function to write the ending Bisection metrics


   private:
        // Configuration variables
        int m_MaxOuter = 50;                                               // Number of outer iterations (one full cycle through all parameters)
        int m_MaxInner = 20;                                                // Number of inner iterations (bisections) applied to each parameter
        double m_ConvVal = 1E-6;                                            // Convergence value (parsed for parity with the legacy configuration but,
                                                                             // consistent with the pre-existing implementation, not currently used to
                                                                             // trigger early termination)

        // Solution tracking variables
        int m_NumParams = 0;                                                // Number of parameters being optimized
        int m_CurIter = 0;                                                  // Current outer iteration
        int m_AlgCount = 0;                                                 // Number of model evaluations performed by the algorithm
        std::vector<double> m_LowerBounds;                                  // Lower bound (transformed) of each parameter
        std::vector<double> m_UpperBounds;                                  // Upper bound (transformed) of each parameter
        std::vector<double> m_CurrentValues;                                // Current parameter values, which are held while one parameter is searched

        // State of the current outer iteration
        bool m_bSearchParameters = false;                                   // true: every parameter is searched; false: only the best solution is solved
        bool m_bBestSolved = false;                                         // false: the best solution still has to be solved
        int m_NumInner = 0;                                                 // Number of inner iterations applied to each parameter
        int m_NumBatches = 0;                                               // Number of batches solved in the iteration
        int m_NumProgress = 0;                                              // Counter for the progress shown on the console
        long long m_NumRandoms = 0;                                         // Random numbers used to choose starting points

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the search resumed from a checkpoint
        int m_ResumedIteration = -1;                                        // Outer iteration of the checkpoint the search resumed from
        BisCheckpointStatus m_ResumedStatus = BisCheckpointStatus::Pending; // Status of the checkpoint the search resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish a pending iteration (-1: none pending)
        int m_ResumedPoints = 0;                                            // Number of points in the pending iteration
        bool m_bCheckpointComplete = false;                                 // true: the latest checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Warm start variables specific to the bisection algorithm
        bool m_bCheckRecord = false;                                        // true: the resumed iteration may already be in the output file
        std::vector<BisBatch> m_RestoredBatches;                            // Batches of the resumed iteration that were already solved

        // Solution functions
        std::vector<double> BuildCandidate(std::vector<double> baseValues, int paramIndex, double paramValue); // Builds a full parameter vector, substituting a single parameter's value
        void StartIteration(void);                                          // Function to start the next outer iteration
        void EvaluateIteration(void);                                       // Function to perform the current outer iteration and record it
        void SearchParameter(int entryParam);                               // Function to apply bisection to one parameter
        std::vector<double> SolveBatch(const std::vector<std::vector<double>>& points); // Function to solve a batch, unless its results were restored
        void SetParameterGroup(const std::vector<double>& parameters);      // Function to set values into the parameter group

        // Start functions
        void StartAnalysis(void);                                           // Function to start a new search from the initial parameter values
        void RestoreCheckpoint(BisCheckpoint checkpoint);                   // Function to restore the search, reconciling changes to the setup

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        std::string DescribeState(void);                                    // Function to format the state of the search, for either section
        void WriteCheckpointPending(void);                                  // Function to write the setup and state at the start of the iteration
        void WriteCheckpointResults(const BisBatch& batch);                 // Function to append the points and objectives of a batch
        void WriteCheckpointEvaluated(void);                                // Function to append the state at the end of the iteration
        void WriteCheckpointComplete(void);                                 // Function to mark the iteration as the end of the analysis
        static std::optional<BisCheckpoint> ReadCheckpointFile(const std::filesystem::path& path); // Function to read one checkpoint file
        static std::optional<BisCheckpoint> ReadLatestCheckpoint(void);     // Function to read the most recent usable checkpoint
}; 

void BIS_Program(int argC, StringType argV[]);

#endif 
