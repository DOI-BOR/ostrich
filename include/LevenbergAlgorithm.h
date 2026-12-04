#ifndef LEVENBERG_ALGORITHM_H
#define LEVENBERG_ALGORITHM_H

#include "MyHeaderInc.h"

// Include C classes
#include <mpi.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>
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

The analysis is checkpointed to one file per iteration, OstGmlIteration_<i>.txt. Files are never deleted. Each file is built up in sections as the iteration
progresses, and a section only counts once its closing line has been written:
- Pending:   written once the Jacobian samples of the iteration are created. Holds the settings, the parameters and bounds, the state carried into the
             iteration, and the samples (as a JacobianRecord without results).
- Jacobian:  appended once the samples are solved and the Jacobian is calculated. Holds the JacobianRecord with results, in human-readable form.
- Evaluated: appended once the lambda search is done and the iteration is recorded. Holds the new best solution and the step size for the next iteration.
- Complete:  appended to the file of the final iteration when the analysis ends.
A warm start reads every file, rebuilding the Jacobian of each iteration, and resumes from the most recent section of the most recent file.
**************************************************************************************************************************************************************/

// Progress of the iteration held in a checkpoint file, given by the last complete section of the file
enum class GmlCheckpointStatus {
    Pending,                                                                     // Samples created, not yet all solved
    Jacobian,                                                                    // Jacobian calculated, lambda search not finished
    Evaluated,                                                                   // Iteration finished and recorded
    Complete                                                                     // Analysis finished after this iteration
};

// State of the analysis read from one checkpoint file
struct GmlCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                                  // Checkpoint file the state was read from
    int version = 0;                                                             // Checkpoint format version
    int iteration = 0;                                                           // Iteration the file belongs to
    GmlCheckpointStatus status = GmlCheckpointStatus::Pending;                   // Most recent complete section of the file

    // Settings of the analysis when the checkpoint was written, compared with the input file when warm starting
    int maximumIterations = 0;                                                   // MaximumIterations
    double convergenceTolerance = 0.0;                                           // ConvergenceTolerance
    double initialStepSize = 0.0;                                                // StepSize of the input file
    double stepScale = 0.0;                                                      // StepScale
    double stepTolerance = 0.0;                                                  // StepTolerance
    int minimumLambdas = 0;                                                      // MinimumLambdas
    int derivativeType = FIRST_FORWARD;                                          // DerivativeType
    int numberOfProcesses = 0;                                                   // MPI processes, which set the number of lambdas tried

    // Parameters, in the order used by every vector, with their bounds (transformed)
    std::vector<std::string> parameterNames;
    std::vector<double> lowerBounds;
    std::vector<double> upperBounds;

    // State carried into the iteration
    double stepSize = 0.0;                                                       // Step size used for the samples of the iteration
    double objectiveTolerance = std::numeric_limits<double>::infinity();         // Objective tolerance of the previous iteration
    double bestObjective = std::numeric_limits<double>::infinity();              // Best objective, infinite before the first solve
    std::vector<double> bestAlternative;                                         // Best solution, the base point of the samples
    bool includesBasePoint = false;                                              // true if the base point is solved with the samples
    JacobianRecord samples;                                                      // Samples of the iteration, without results

    // Jacobian section
    std::optional<JacobianRecord> jacobian;                                      // Jacobian of the iteration, once calculated

    // Evaluated section, which replaces the state carried into the iteration
    double evaluatedBestObjective = std::numeric_limits<double>::infinity();     // Best objective after the iteration
    std::vector<double> evaluatedBestAlternative;                                // Best solution after the iteration
    double evaluatedObjectiveTolerance = std::numeric_limits<double>::infinity();// Objective tolerance of the iteration
    double evaluatedStepSize = 0.0;                                              // Step size for the next iteration
};


class LevenbergAlgorithm : public Algorithm {
   public:
      LevenbergAlgorithm(void);
      ~LevenbergAlgorithm(void){ DBG_PRINT("LevenbergAlgorithm::DTOR"); Destroy(); }
      void Destroy(void);            

      // Warm start functions
      static bool CheckpointsExist();                                        // true if checkpoint files are in the working directory
      static std::string CheckpointFilePattern();                            // Pattern of the checkpoint file names, for messages

      // Solution funcitons
      void Optimize(void);
      void Calibrate(void);

      // Output functions
      void WriteStartingMetrics(void);
      void WriteEndingMetrics(void);
      //int  GetCurrentIteration(void) { return m_CurIter; }

  private:
      void InitFromFile(IroncladString pLevFileName); 
      void CalibrateGML(void);
      void AdjustLambda(void);
      double TryLambda(double lambda);
      void CalcJacobian(void);
      void CalcNormal(void);      
      void CalcScale(void);      
      void CalcAlpha(double lambda);
      void CalcUpgrade(void);
      void CalcGamma(void);
      void CalcBeta(void);
      void AdjModelParams(void);      

      //GML-MS routines
      void   GetRndParamSet(MyPoint *Point);
      double GetMinDist(MyPoint * Point, ParameterList * List);
      void CopyPoint(MyPoint * from, MyPoint * to, int np);
      void InsertParamSet(void);

      std::vector<double> CreateInitialLambdas();
      std::vector<double> CreateAdditionalLambdas(double lambda, int direction);

      // Warm start tracking variables (shared convention, see the warm start conventions page of the developer documentation)
      bool m_bResumed = false;                                               // true: the analysis resumed from a checkpoint
      int m_ResumedIteration = -1;                                           // Iteration of the checkpoint the analysis resumed from
      GmlCheckpointStatus m_ResumedStatus = GmlCheckpointStatus::Pending;    // Status of the checkpoint the analysis resumed from
      int m_ResumedSolves = -1;                                              // Model solves needed to finish the resumed iteration (-1: none pending)
      bool m_bCheckpointComplete = false;                                    // true: the latest checkpoint has been marked complete
      std::vector<std::string> m_WarmStartNotes;                             // Differences between the checkpoint and the current setup

      // Warm start variables specific to GML
      int m_SolvesAtResume = 0;                                              // Model solves of the previous run, to count the solves of the resumed iteration
      double m_InitialStepSize = 0.0;                                        // StepSize of the input file, compared with the checkpoint

      // Working values of the solution loop in Optimize(), created by StartAnalysis() or RestoreCheckpoints().
      // The lasting state of the analysis (best solution, iteration, step size, objective tolerance) is kept in members and is set directly by those
      // functions. Only values that belong to the current pass through the loop are kept here, so that they stay local to Optimize().
      struct LoopState {
          std::vector<std::vector<double>> samples;                          // Samples to solve, or the solved Jacobian samples
          std::vector<bool> lockedParameters;                                // Parameters locked out of the Jacobian
          std::vector<std::vector<double>> jacobian;                         // Jacobian of each iteration
          std::vector<double> objectivesJacobian;                            // Objectives of the solved Jacobian samples
          bool jacobianSolve = true;                                         // true: solve the samples next; false: go to the lambda search
          bool includesBasePoint = false;                                    // true: the last sample is the base point, solved with the samples
          bool continueIterations = true;                                    // false: the analysis is finished
      };

      // Start functions. Each returns the working values of the solution loop; the bounds are the current transformed bounds of the parameters.
      LoopState StartAnalysis(const std::vector<double>& lowerValues, const std::vector<double>& upperValues); // Starts a new analysis
      LoopState RestoreCheckpoints(const std::vector<GmlCheckpoint>& checkpoints, const std::vector<double>& lowerValues,
                                   const std::vector<double>& upperValues);  // Restores the analysis, reconciling changes to the setup

      // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2, ReadUtility and MathClass.
      void WriteCheckpointPending(const std::vector<std::vector<double>>& samples, const std::vector<bool>& lockedParameters,
                                  bool includesBasePoint);                   // Creates the checkpoint file of the current iteration
      void WriteCheckpointJacobian(const std::vector<std::vector<double>>& samples, const std::vector<double>& objectives,
                                   const std::vector<bool>& lockedParameters, const std::vector<double>& derivatives); // Appends the Jacobian
      void WriteCheckpointEvaluated(int iteration);                          // Appends the result of an iteration
      void WriteCheckpointComplete(int iteration);                           // Marks the file of the final iteration as the end of the analysis
      static std::optional<GmlCheckpoint> ReadCheckpointFile(const std::filesystem::path& file); // Reads one checkpoint file
      std::vector<GmlCheckpoint> ReadCheckpoints();                          // Reads the checkpoints of every iteration, up to the most recent usable one

      int m_Iteration = 0;
      int m_NumIterationMaximum = 0;

      double m_ObjectiveTolerance = INFINITY;
      double m_ObjectiveToleranceMaximum = 0;
     
      double m_StepSize = INFINITY;
      double m_StepSizeScaleFactor = 2;
      double m_StepToleranceMaximum = 0;

      int m_LambdasMinimum = 1;
      int m_DerivativeType = FIRST_FORWARD;

      ParameterList * m_pList;
  

      int m_NumParams;  //number of parameters
      int m_NumObs;     //number of observations
}; 

void LEV_Program(int argc, StringType argv[]);
//void GMLMS_Program(int argc, StringType argv[]);

#endif /* LEVENBERG_ALGORITHM_H */

