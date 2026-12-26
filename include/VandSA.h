/**************************************************************************************************************************************************************

Simulated Annealing (SA) based on: Vanderbilt and Louie. 1984. "A Monte Carlo Simulated Annealing Approach to Optimization over Continuous Variables".
Journal of Computational Physics. vol. 56, pg. 259-271. The design space is first "melted" with a random walk to estimate the initial temperature. The system
is then cooled over a series of outer iterations. Within each outer iteration, a number of transitions are attempted and accepted according to the Metropolis
criterion. With the Vanderbilt-Louie transition method, the step distribution is adapted after each outer iteration using the covariance of the accepted
parameter sets. Transitions are generated in batches that are solved using the shared, asynchronous MPI work-farming functionality provided by the Algorithm
base class.

**************************************************************************************************************************************************************/

#ifndef VAND_SA_H
#define VAND_SA_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <stdlib.h>

// Include C++ classes
#include <algorithm>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <vector>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "StatUtility.h"
#include "ParameterGroup.h"
#include "ReadUtility.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"
#include "WriteUtility2.h"

/**************************************************************************************************************************************************************
Warm start checkpoint

The analysis is checkpointed to one file per outer iteration, OstVsaIteration_<i>.txt. Iteration zero solves the initial parameter values and melts the design
space. Files are never deleted. Each file is built up in sections as the iteration progresses, and a section only counts once its closing line has been
written:
- Pending:   written when the iteration starts. Holds the settings, the parameters and bounds, and the state carried into the iteration.
- Samples:   appended before each batch of model solves. Holds the parameter sets of the batch.
- Results:   appended after each batch of model solves. Holds the objectives, and whether each transition was accepted.
- Evaluated: appended once the iteration is finished and recorded. Holds the state carried into the next iteration.
- Complete:  appended to the file of the final iteration when the analysis ends.

A warm start resumes from the most recent file. An unfinished iteration is repeated from its start, taking the parameter sets, objectives and accepted
transitions of its batches from the file, so none of the random choices made before the interruption are made again.
**************************************************************************************************************************************************************/

// Progress of the iteration held in a checkpoint file, given by the last complete section of the file
enum class VsaCheckpointStatus {
    Pending,                                                                // Iteration started, no batch of model solves finished
    Solves,                                                                 // At least one batch of model solves finished
    Evaluated,                                                              // Iteration finished and recorded
    Complete                                                                // Analysis finished after this iteration
};

// State carried from one iteration to the next
struct VsaState {
    // Best solution, which is where the transitions of an iteration start
    double bestObjective = std::numeric_limits<double>::infinity();         // Best objective, infinite before the first solve
    bool bestSolved = false;                                                // false: the best solution still has to be solved
    std::vector<double> bestAlternative;                                    // Best solution (transformed)

    // Temperature schedule, set by the melting operation
    double initialTemperature = 0.00;                                       // Initial temperature
    double currentTemperature = 0.00;                                       // Current temperature
    double temperatureFactor = 0.00;                                        // Temperature reduction factor
    std::vector<std::vector<double>> stepMatrix;                            // Step distribution matrix (Q), one vector for each row

    // Convergence and acceptance probabilities
    double convergence = 0.00;                                              // Current convergence value
    double initialProbability = 0.00;                                       // Average acceptance probability of the first equilibration
    double currentProbability = 0.00;                                       // Average acceptance probability of the latest equilibration

    // Counters reported in the ending metrics
    int meltingEvaluations = 0;                                             // Melting evaluations
    int transitionEvaluations = 0;                                          // Transition evaluations
    int equilibrations = 0;                                                 // Equilibrations
    int rejected = 0;                                                       // Rejected transitions
    int uphill = 0;                                                         // Accepted uphill transitions
    int downhill = 0;                                                       // Accepted downhill transitions
    int upperViolations = 0;                                                // Upper bound violations
    int lowerViolations = 0;                                                // Lower bound violations
};

// One batch of model solves
struct VsaBatch {
    int number = 0;                                                         // Position of the batch within the iteration, from zero
    std::vector<std::vector<double>> samples;                               // Parameter sets (transformed)
    int upperViolations = 0;                                                // Upper bound violations so far, once the parameter sets were created
    int lowerViolations = 0;                                                // Lower bound violations so far, once the parameter sets were created
    std::vector<double> objectives;                                         // Objective of each parameter set, empty until solved
    std::vector<bool> accepted;                                             // Whether each transition was accepted, empty if they are not transitions
    bool finished = false;                                                  // true: the results were restored from a checkpoint
};

// Contents of one checkpoint file
struct VsaCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                             // Checkpoint file the state was read from
    int version = 0;                                                        // Checkpoint format version
    int iteration = -1;                                                     // Outer iteration the file belongs to
    VsaCheckpointStatus status = VsaCheckpointStatus::Pending;              // Most recent complete section of the file

    // Settings when the checkpoint was written, by their keyword in the input file. Kept as text, since they are only compared.
    std::map<std::string, std::string> settings;

    // Parameters, in the order used by every vector, with their bounds (transformed)
    std::vector<std::string> parameterNames;
    std::vector<double> lowerBounds;
    std::vector<double> upperBounds;

    // Sections of the file, in the order they are written
    VsaState state;                                                         // State carried into the iteration
    std::vector<VsaBatch> batches;                                          // Batches of model solves. The last one may not have been solved.
    std::optional<VsaState> evaluated;                                      // State after the iteration, once finished
};


class VandSA : public Algorithm {
   public:
        // Define constructors and destructors
        VandSA();
        ~VandSA(void){ DBG_PRINT("VandSA::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist(void);                                 // true if checkpoint files are in the working directory
        static std::string CheckpointFilePattern(void);                     // Pattern of the checkpoint file names, for messages

        // Solution functions
        void Optimize(void);                                                // Function to optimize a solution using Vanderbilt-Louie SA

        // Output functions
        void WriteStartingMetrics(void);                                     // Function to write the starting SA metrics
        void WriteEndingMetrics(void);                                       // Function to write the ending SA metrics

   private:
        // Working values of the solution loop in Optimize(), created by StartAnalysis() or RestoreCheckpoint(). The lasting state of the analysis is
        // kept in members and is set directly by those functions.
        struct LoopState {
            bool solveMovedBest = false;                                    // true: solve and record a moved solution that no further iteration will solve
            bool startIteration = true;                                     // true: start a new iteration; false: finish the interrupted one
            bool continueIterations = true;                                 // false: the analysis is finished
        };

        // Configuration variables
        int m_MaxOuter = 20;                                                // Maximum number of outer iterations (temperature reductions)
        int m_MaxInner = 10;                                                // Number of transitions attempted per outer iteration
        int m_NumMelts = 100;                                               // Number of evaluations used to determine the initial temperature
        double m_TempFactor = 0.90;                                         // Temperature reduction factor
        double m_FinalTemp = 10.00;                                         // User-specified final temperature
        bool m_bUserFinalTemp = false;                                      // true: the user has specified the desired final temperature
        TransMethodType m_TransitionMethod = TRANS_GAUSS;                   // How transitions are generated
        double m_StopVal = 0.001;                                           // Convergence tolerance used to stop the analysis

        // Solution tracking variables
        int m_NumOuter = 0;                                                 // Counter for the current outer iteration number
        double m_InitTemp = 10.00;                                          // Initial temperature, computed by the melting operation
        double m_CurTemp = 10.00;                                           // Current temperature
        double m_CurStop = 1.00;                                            // Current convergence value to be compared against m_StopVal
        std::vector<double> m_Current;                                      // Current (most recently accepted) parameter set
        int m_BatchSize = 1;                                                // Number of transitions evaluated concurrently
        std::vector<double> m_LowerBounds;                                  // Lower bound of each parameter (transformed)
        std::vector<double> m_UpperBounds;                                  // Upper bound of each parameter (transformed)
        bool m_bBestSolved = false;                                         // false: the best solution still has to be solved
        std::map<std::string, std::string> m_Settings;                      // Settings in the input file, before the melting operation adjusts them

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the analysis resumed from a checkpoint
        int m_ResumedIteration = -1;                                        // Outer iteration of the checkpoint the analysis resumed from
        VsaCheckpointStatus m_ResumedStatus = VsaCheckpointStatus::Pending; // Status of the checkpoint the analysis resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish the resumed iteration (-1: none)
        bool m_bCheckpointComplete = false;                                 // true: the latest checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Warm start variables specific to simulated annealing
        int m_SolvesAtResume = 0;                                           // Model solves of the previous run, to count those of the resumed iteration
        bool m_bCheckRecord = false;                                        // true: the resumed iteration may already be in the output file
        int m_NumBatches = 0;                                               // Batches of model solves started in the current iteration
        std::vector<VsaBatch> m_RestoredBatches;                            // Batches of the resumed iteration that were already started

        // Matrices needed for the implementation of Vanderbilt and Louie (1984)
        std::vector<std::vector<double>> m_Q;                               // Step distribution matrix
        std::vector<std::vector<double>> m_QT;                              // Q transpose
        std::vector<std::vector<double>> m_Cov;                             // Covariance matrix ('s')
        std::vector<std::vector<double>> m_Shape;                           // Random walk shape matrix ('S')

        // Metrics
        int m_MeltCount = 0;                                                // Number of melting evaluations
        int m_TransCount = 0;                                               // Number of transition evaluations
        int m_EquilCount = 0;                                               // Number of equilibrations
        int m_NumAborts = 0;                                                // Number of rejected transitions
        int m_NumUprViols = 0;                                              // Counter for upper bound violations
        int m_NumLwrViols = 0;                                              // Counter for lower bound violations
        int m_NumUphill = 0;                                                // Number of accepted uphill transitions
        int m_NumDownhill = 0;                                              // Number of accepted downhill transitions
        double m_CurProb = -1.00;                                           // Average acceptance probability of the latest equilibration
        double m_InitProb = -1.00;                                          // Average acceptance probability of the first equilibration
        double m_TotProb = 0.00;                                            // Accumulated acceptance probability within an equilibration
        int m_NumProbTests = 0;                                             // Number of acceptance probability tests within an equilibration

        // Solution functions
        void Initialize(void);                                              // Function to evaluate the starting point and nearby perturbations
        void Melt(void);                                                    // Function to melt the design space and set the temperature schedule
        void Equilibrate(void);                                             // Function to perform the transitions at the current temperature
        std::vector<double> VanderbiltTransition(void);                     // Function to generate a Vanderbilt-Louie transition from the current point
        std::vector<double> GaussTransition(double currentObjective);       // Function to generate a Gaussian transition from the current point
        bool AcceptTransition(double proposalObjective, double currentObjective, std::optional<bool> restored); // Metropolis acceptance test
        void UpdateStepMatrix(std::vector<std::vector<double>> transitions); // Function to update the step distribution matrix (Q)
        void GenerateRandomMove(std::vector<double>& parameters);           // Function to randomly displace a parameter set (melting)
        std::vector<double> CorrectParameters(std::vector<double> parameters); // Function to apply any parameter corrections
        void SetParameterGroup(std::vector<double> parameters);             // Function to set values into the parameter group

        // Start functions. Each returns the working values of the solution loop.
        LoopState StartAnalysis(void);                                      // Function to start a new analysis
        LoopState RestoreCheckpoint(VsaCheckpoint checkpoint);              // Function to restore the analysis, reconciling changes to the setup

        // Steps of the solution loop
        VsaBatch CreateBatch(const std::function<std::vector<std::vector<double>>(void)>& createSamples); // Function to start a batch of model solves
        void SolveBatch(VsaBatch& batch);                                   // Function to solve a batch, unless its results were restored
        void SolveBest(void);                                               // Function to solve a best solution that was moved by a warm start
        bool KeepIterating(void);                                           // Function to check if the analysis continues after the current iteration
        void RecordIteration(void);                                         // Function to write the current iteration to the output file

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        std::map<std::string, std::string> DescribeSettings(void);          // Function to describe the settings, to compare them between runs
        VsaState CurrentState(void);                                        // Function to collect the lasting state of the analysis
        void SetCurrentState(const VsaState& state);                        // Function to set the lasting state of the analysis
        void AppendToCheckpoint(const std::string& section);                // Function to append a section to the file of the current iteration
        void WriteCheckpointPending(void);                                  // Function to create the checkpoint file of the current iteration
        void WriteCheckpointSamples(const VsaBatch& batch);                 // Function to append the parameter sets of a batch
        void WriteCheckpointResults(const VsaBatch& batch);                 // Function to append the results of a batch, unless they were restored
        void WriteCheckpointEvaluated(void);                                // Function to append the result of the iteration
        void WriteCheckpointComplete(void);                                 // Function to mark the final iteration as the end of the analysis
        static std::optional<VsaCheckpoint> ReadCheckpointFile(const std::filesystem::path& path); // Function to read one checkpoint file
        static std::optional<VsaCheckpoint> ReadLatestCheckpoint(void);     // Function to read the most recent usable checkpoint
};

void VSA_Program(int argC, StringType argV[]);

#endif
