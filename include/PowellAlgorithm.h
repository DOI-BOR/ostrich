/**************************************************************************************************************************************************************

Powell's method is a zero-order (derivative-free) optimization algorithm, which utilizes the concept of conjugate directions to determine the optimal search
direction. Each iteration performs a line search along each of the current search directions, followed by a line search along the constructed conjugate
direction. Line searches are performed by the OptSearchClass2 class, with model evaluations solved using the shared, asynchronous MPI work-farming
functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

#ifndef POWELL_ALGORITHM_H
#define POWELL_ALGORITHM_H

// Include C classes
#include <mpi.h>
#include <math.h>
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
#include "OptSearchClass.h"
#include "ParameterGroup.h"
#include "ReadUtility.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"
#include "WriteUtility2.h"

/**************************************************************************************************************************************************************
Warm start checkpoint

The analysis is checkpointed to one file per iteration, OstPowellIteration_<i>.txt. Iteration zero solves the initial parameter values. Files are never
deleted. Each file is built up in sections as the iteration progresses, and a section only counts once its closing line has been written:
- Pending:   written when the iteration starts. Holds the settings, the parameters and bounds, and the state carried into the iteration.
- Solves:    appended after each batch of model solves. Holds the parameter sets of the batch and their objectives.
- Evaluated: appended once the iteration is finished and recorded. Holds the state carried into the next iteration.
- Complete:  appended to the file of the final iteration when the analysis ends.

A warm start resumes from the most recent file. An unfinished iteration is repeated from its start, taking the objectives of the batches that were finished
from the file. The search has no random elements, so it asks for the same parameter sets again and continues with the first batch that was not finished.
**************************************************************************************************************************************************************/

// Progress of the iteration held in a checkpoint file, given by the last complete section of the file
enum class PowellCheckpointStatus {
    Pending,                                                                // Iteration started, no batch of model solves finished
    Solves,                                                                 // At least one batch of model solves finished
    Evaluated,                                                              // Iteration finished and recorded
    Complete                                                                // Analysis finished after this iteration
};

// State carried from one iteration to the next
struct PowellState {
    // Current solution
    double objective = std::numeric_limits<double>::infinity();             // Objective of the current point
    bool pointSolved = false;                                               // false: the current point still has to be solved
    std::vector<double> point;                                              // Current point (transformed)

    // Search directions, one for each parameter
    std::vector<std::vector<double>> searchDirections;

    // Change in the objective over the most recent iterations, as many as are needed to check convergence
    std::vector<double> objectiveChanges;

    // Counters reported in the ending metrics
    int algorithmEvaluations = 0;                                           // Evaluations outside of the line search
    int restarts = 0;                                                       // Times the search directions were reset
    int upperViolations = 0;                                                // Upper bound violations
    int lowerViolations = 0;                                                // Lower bound violations
    OptSearchClass2::Counters searchCounters;                               // Metrics of the line searches
};

// One batch of model solves
struct PowellSolves {
    std::vector<std::vector<double>> samples;                               // Parameter sets (transformed)
    std::vector<double> objectives;                                         // Objective of each parameter set
};

// Contents of one checkpoint file
struct PowellCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                             // Checkpoint file the state was read from
    int version = 0;                                                        // Checkpoint format version
    int iteration = -1;                                                     // Iteration the file belongs to
    PowellCheckpointStatus status = PowellCheckpointStatus::Pending;        // Most recent complete section of the file

    // Settings of the analysis when the checkpoint was written, compared with the input file when warm starting
    int maxIterations = 0;                                                  // MaxIterations
    double convergenceValue = 0.0;                                          // ConvergenceVal
    std::string lineSearch;                                                 // Description of the line search settings

    // Parameters, in the order used by every vector, with their bounds (transformed)
    std::vector<std::string> parameterNames;
    std::vector<double> lowerBounds;
    std::vector<double> upperBounds;

    // Sections of the file, in the order they are written
    PowellState state;                                                      // State carried into the iteration
    std::vector<PowellSolves> solves;                                       // Batches of model solves finished so far
    std::optional<PowellState> evaluated;                                   // State after the iteration, once finished
};


class PowellAlgorithm : public Algorithm {
    public:
        // Define constructors and destructors
        PowellAlgorithm();
        ~PowellAlgorithm(void) { DBG_PRINT("PowellAlgorithm::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist(void);                                 // true if checkpoint files are in the working directory
        static std::string CheckpointFilePattern(void);                     // Pattern of the checkpoint file names, for messages

        // Solution functions
        void Optimize(void);                                                // Function to optimize a solution using Powell's method

        // Output functions
        void WriteStartingMetrics(void);                                    // Function to write the starting Powell metrics
        void WriteEndingMetrics(void);                                      // Function to write the ending Powell metrics

    private:
        // Working values of the solution loop in Optimize(), created by StartAnalysis() or RestoreCheckpoint(). The lasting state of the analysis is
        // kept in members and is set directly by those functions.
        struct LoopState {
            bool solveMovedPoint = false;                                   // true: solve and record a moved point that no further iteration will solve
            bool startIteration = true;                                     // true: start a new iteration; false: finish the interrupted one
            bool continueIterations = true;                                 // false: the analysis is finished
        };

        // Configuration variables
        int m_MaxIter = 20;                                                 // Maximum number of iterations
        double m_ConvVal = 1E-6;                                            // Convergence value for the change in objective between iterations
        const int m_MaxStallCount = 3;                                      // Number of converged iterations required to stop the analysis

        // Solution tracking variables
        int m_NumDirs = 0;                                                  // Number of search directions
        std::vector<std::vector<double>> m_SearchDirs;                      // Search directions
        OptSearchClass2* m_pSearch = NULL;                                  // 1-dimensional search
        int m_CurIter = 0;                                                  // Current iteration
        std::vector<double> m_LowerBounds;                                  // Lower bound of each parameter (transformed)
        std::vector<double> m_UpperBounds;                                  // Upper bound of each parameter (transformed)

        // State carried between iterations with the search directions, as described in PowellState
        double m_Objective = std::numeric_limits<double>::infinity();       // Objective of the current point
        bool m_bPointSolved = false;                                        // false: the current point still has to be solved
        std::vector<double> m_Point;                                        // Current point (transformed)
        std::vector<double> m_ObjectiveChanges;                             // Change in the objective over the most recent iterations

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the analysis resumed from a checkpoint
        int m_ResumedIteration = -1;                                        // Iteration of the checkpoint the analysis resumed from
        PowellCheckpointStatus m_ResumedStatus = PowellCheckpointStatus::Pending;  // Status of the checkpoint the analysis resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish the resumed iteration (-1: none)
        bool m_bCheckpointComplete = false;                                 // true: the latest checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Warm start variables specific to Powell
        int m_SolvesAtResume = 0;                                           // Model solves of the previous run, to count those of the resumed iteration
        bool m_bCheckRecord = false;                                        // true: the resumed iteration may already be in the output file
        int m_NumBatches = 0;                                               // Batches of model solves made in the current iteration
        std::vector<PowellSolves> m_RestoredSolves;                         // Batches of the resumed iteration that were already solved

        // Metrics
        int m_AlgCount = 0;                                                 // Number of evaluations made by the algorithm (outside of the line search)
        int m_NumRestarts = 0;                                              // Number of times the search directions were reset
        int m_NumUprViols = 0;                                              // Counter for upper bound violations
        int m_NumLwrViols = 0;                                              // Counter for lower bound violations

        // Solution functions
        std::vector<double> Evaluate(std::vector<std::vector<double>> samples); // Function to solve a set of parameter sets and track the best solution
        bool LineMinimize(std::vector<double>& direction);                  // Function to minimize along a direction and step the current point
        void ResetSearchDirections(void);                                   // Function to reset the search directions to the unit vectors
        void SetParameterGroup(std::vector<double> parameters);             // Function to set values into the parameter group

        // Start functions. Each returns the working values of the solution loop.
        LoopState StartAnalysis(void);                                      // Function to start a new analysis
        LoopState RestoreCheckpoint(PowellCheckpoint checkpoint);           // Function to restore the analysis, reconciling changes to the setup

        // Steps of the solution loop
        void SolvePoint(void);                                              // Function to solve the current point
        void SearchAllDirections(void);                                     // Function to search along each of the search directions
        void SearchConjugateDirection(void);                                // Function to search along the conjugate direction and update the directions
        bool KeepIterating(void);                                           // Function to check if the analysis continues after the current iteration
        void RecordIteration(double objectiveChange);                       // Function to write the current iteration to the output file

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        PowellState CurrentState(void);                                     // Function to collect the lasting state of the analysis
        void SetCurrentState(const PowellState& state);                     // Function to set the lasting state of the analysis
        void AppendToCheckpoint(const std::string& section);                // Function to append a section to the file of the current iteration
        void WriteCheckpointPending(void);                                  // Function to create the checkpoint file of the current iteration
        void WriteCheckpointSolves(int batch, const PowellSolves& solves);  // Function to append a batch of model solves
        void WriteCheckpointEvaluated(void);                                // Function to append the result of the iteration
        void WriteCheckpointComplete(void);                                 // Function to mark the final iteration as the end of the analysis
        static std::optional<PowellCheckpoint> ReadCheckpointFile(const std::filesystem::path& path);  // Function to read one checkpoint file
        static std::optional<PowellCheckpoint> ReadLatestCheckpoint(void);  // Function to read the most recent usable checkpoint
};

void PWL_Program(int argC, StringType argV[]);

#endif /* POWELL_ALGORITHM_H */
