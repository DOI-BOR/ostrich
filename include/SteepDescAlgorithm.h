#ifndef STEEP_DESC_ALGORITHM_H
#define STEEP_DESC_ALGORITHM_H

#include "MyHeaderInc.h"

// Include C classes
#include <mpi.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

// Include C++ classes
#include <filesystem>
#include <limits>
#include <optional>
#include <string>
#include <vector>

// Include custom classes
#include "Algorithm.h"
#include "ParameterGroup.h"
#include "ParameterABC.h"
#include "ObservationGroup.h"
#include "Observation.h"
#include "MathClass.h"
#include "Exception.h"
#include "Utility.h"
#include "WriteUtility2.h"

/**************************************************************************************************************************************************************
Warm start checkpoint

The analysis is checkpointed to one file per iteration, OstSteepIteration_<i>.txt. Iteration zero solves the initial parameter values. Files are never
deleted. Each file is built up in sections as the iteration progresses, and a section only counts once its closing line has been written:
- Pending:    written when the iteration starts. Holds the settings, the parameters and bounds, the state carried into the iteration, and the gradient samples
              (as a JacobianRecord without results). Iteration zero has no gradient samples.
- Jacobian:   appended once the samples are solved and the gradient is calculated. Holds the JacobianRecord with results.
- LineSearch: appended after each round of the line search. Holds the step sizes tried and their objectives.
- Evaluated:  appended once the line search is done and the iteration is recorded. Holds the state carried into the next iteration.
- Complete:   appended to the file of the final iteration when the analysis ends.
A warm start resumes from the most recent section of the most recent file.
**************************************************************************************************************************************************************/

// Progress of the iteration held in a checkpoint file, given by the last complete section of the file
enum class SteepCheckpointStatus {
    Pending,                                                            // Iteration started, gradient not yet calculated
    Jacobian,                                                           // Gradient calculated, line search not finished
    Evaluated,                                                          // Iteration finished and recorded
    Complete                                                            // Analysis finished after this iteration
};

// State carried from one iteration to the next
struct SteepState {
    double bestObjective = std::numeric_limits<double>::infinity();     // Best objective, infinite before the first solve
    std::vector<double> bestAlternative;                                // Best solution (transformed)
    double stepScale = -1.00;                                           // Step size that starts the next line search, negative until it is first set
    std::vector<double> objectiveChanges;                               // Relative reduction of up to the last three iterations
    int upperViolations = 0;                                            // Number of upper bound violations so far
    int lowerViolations = 0;                                            // Number of lower bound violations so far
};

// One round of the line search
struct SteepLineSearchRound {
    std::vector<double> multipliers;                                    // Step sizes tried
    std::vector<double> objectives;                                     // Objective of each step size
};

// Contents of one checkpoint file
struct SteepCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                         // Checkpoint file the state was read from
    int version = 0;                                                    // Checkpoint format version
    int iteration = -1;                                                 // Iteration the file belongs to
    SteepCheckpointStatus status = SteepCheckpointStatus::Pending;      // Most recent complete section of the file

    // Settings of the analysis when the checkpoint was written, compared with the input file when warm starting
    int maxIterations = 0;                                              // MaxIterations
    double convergenceValue = 0.0;                                      // ConvergenceVal
    int numSearchPoints = 0;                                            // NumSearchPoints
    int numberOfProcesses = 0;                                          // MPI processes, which set the step sizes tried if NumSearchPoints is not set

    // Parameters, in the order used by every vector, with their bounds (transformed)
    std::vector<std::string> parameterNames;
    std::vector<double> lowerBounds;
    std::vector<double> upperBounds;

    // Sections of the file, in the order they are written
    SteepState state;                                                   // State carried into the iteration
    std::optional<JacobianRecord> samples;                              // Gradient samples, without results (none in iteration zero)
    std::optional<JacobianRecord> jacobian;                             // Gradient samples with results, once calculated
    std::vector<SteepLineSearchRound> lineSearch;                       // Rounds of the line search finished so far
    std::optional<SteepState> evaluated;                                // State after the iteration, once finished
};

/******************************************************************************
class SteepDescAlgorithm

The Steepest Descent algorithm is a first-order optimization algorithm, which 
utilizes the negative of the gradient to determine the optimal search 
direction. Each iteration computes the gradient (via parallel finite-
difference evaluations) and then performs a parallel batch line search along 
the resulting descent direction to determine the step size.
******************************************************************************/
class SteepDescAlgorithm : public Algorithm
{
   public:
      SteepDescAlgorithm(void);
      ~SteepDescAlgorithm(void){ DBG_PRINT("SteepDescAlgorithm::DTOR"); Destroy(); }
      void Destroy(void);

      // Warm start functions
      static bool CheckpointsExist(void);                               // true if checkpoint files are in the working directory
      static std::string CheckpointFilePattern(void);                   // Pattern of the checkpoint file names, for messages

      // Solution functions
      void Optimize(void);
      void Calibrate(void);

      // Output functions
      void WriteStartingMetrics(void);
      void WriteEndingMetrics(void);

   private:
      // Helper routines for the parallel batch line search
      std::vector<double> CreateInitialStepMultipliers(void);
      std::vector<double> CreateAdditionalStepMultipliers(double bestMultiplier, int direction);
      std::vector<std::vector<double>> CreateLineSearchSamples(std::vector<double> const & basePoint, std::vector<double> const & searchDir,
                                                                std::vector<double> const & multipliers);

      // Working values of the solution loop in Optimize(), created by StartAnalysis() or RestoreCheckpoint(). The lasting state of the
      // analysis (best solution, iteration, step scale, reduction history) is kept in members and is set directly by those functions.
      struct LoopState {
          bool solveBasePoint = false;                                  // true: the best solution has to be solved at its current location
          bool recordBasePoint = false;                                 // true: that solve is the result of the current iteration
          bool startIteration = true;                                   // true: start a new iteration by creating its gradient samples
          bool solveGradient = true;                                    // true: solve the gradient samples; false: the gradient was restored
          bool continueIterations = true;                               // false: the analysis is finished
          std::vector<std::vector<double>> samples;                     // Gradient samples
          std::vector<bool> lockedParameters;                           // Parameters locked out of the gradient
          std::vector<double> gradient;                                 // Gradient at the best solution
          std::vector<SteepLineSearchRound> restoredRounds;             // Line search rounds restored from a checkpoint
      };

      // Start functions. Each returns the working values of the solution loop.
      LoopState StartAnalysis(void);                                    // Starts a new analysis
      LoopState RestoreCheckpoint(SteepCheckpoint checkpoint);          // Restores the analysis, reconciling changes to the setup

      // Steps of the solution loop
      void SolveBasePoint(void);                                        // Solves the best solution at its current location
      void CreateGradientSamples(LoopState& state);                     // Creates the gradient samples of the current iteration
      void SolveGradient(LoopState& state);                             // Solves the gradient samples and calculates the gradient
      double SearchLine(LoopState& state, std::vector<double>& bestLineAlternative);  // Searches along the gradient for the best step
      bool KeepIterating(const std::vector<double>& gradient);          // true if the analysis should continue after the current iteration
      void RecordIteration(double objectiveChange);                     // Writes the current iteration to the output file

      // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2, ReadUtility and MathClass.
      SteepState CurrentState(void);                                    // Collects the lasting state of the analysis
      void SetCurrentState(const SteepState& state);                    // Sets the lasting state of the analysis
      void AppendToCheckpoint(const std::string& section);              // Appends a section to the file of the current iteration
      void WriteCheckpointPending(const LoopState& state);              // Creates the checkpoint file of the current iteration
      void WriteCheckpointJacobian(const LoopState& state, const std::vector<double>& objectives);  // Appends the gradient
      void WriteCheckpointLineSearch(int round, const SteepLineSearchRound& lineSearch);            // Appends a round of the line search
      void WriteCheckpointEvaluated(void);                              // Appends the result of the iteration
      void WriteCheckpointComplete(void);                               // Marks the file of the final iteration as the end of the analysis
      static std::optional<SteepCheckpoint> ReadCheckpointFile(const std::filesystem::path& path);  // Reads one checkpoint file
      static std::optional<SteepCheckpoint> ReadLatestCheckpoint(void); // Reads the most recent usable checkpoint

      //Configuration variables (read from the BeginSteepDescAlg block)
      double m_ConvVal = 1E-6;      //convergence value: searches halt when the relative reduction over
                                     //three successive iterations is less than this value
      int m_MaxIter = 20;           //maximum number of iterations in the overall method
      int m_NumSearchPoints = 0;    //number of candidate step sizes to try in parallel per line-search
                                     //round (0 = size to the number of available MPI workers)

      //finite-difference settings used to compute the gradient (kept as internal
      //defaults, consistent with the legacy OptMathClass behavior)
      double m_StepSize = 0.001;         //relative finite-difference step used to compute the gradient
      double m_StepToleranceMaximum = 0; //parameters whose perturbed range falls below this are locked
      int m_DerivativeType = FIRST_FORWARD;

      //adaptive scale (in normalized search-direction units) used to seed each iteration's
      //parallel batch line search; initialized on first use, then adapted iteration-to-iteration
      double m_CurStepScale = -1.00;

      //Solution tracking variables
      int m_Iteration = 0;                                              // Most recent iteration started
      std::vector<double> m_LowerBounds;                                // Lower bound of each parameter (transformed)
      std::vector<double> m_UpperBounds;                                // Upper bound of each parameter (transformed)

      // Warm start tracking variables
      bool m_bResumed = false;                                          // true: the analysis resumed from a checkpoint
      int m_ResumedIteration = -1;                                      // Iteration of the checkpoint the analysis resumed from
      SteepCheckpointStatus m_ResumedStatus = SteepCheckpointStatus::Pending;  // Status of the checkpoint the analysis resumed from
      int m_ResumedSolves = -1;                                         // Model solves needed to finish the resumed iteration (-1: none)
      bool m_bCheckpointComplete = false;                               // true: the latest checkpoint has been marked complete
      std::vector<std::string> m_WarmStartNotes;                        // Differences between the checkpoint and the current setup

      // Warm start variables specific to Steepest Descent
      int m_SolvesAtResume = 0;                                         // Model solves of the previous run, to count those of the resumed iteration

      //metrics
      int m_NumUprViols = 0;
      int m_NumLwrViols = 0;

      //relative-reduction history used for the 3-iteration convergence check
      std::vector<double> m_dObjFuncHistory;
}; /* end class SteepDescAlgorithm */

void STPDSC_Program(int argc, StringType argv[]);

#endif /* STEEP_DESC_ALGORITHM_H */

