/******************************************************************************
File     : LevenbergAlgorithm.h
Author   : L. Shawn Matott
Copyright: 2003, L. Shawn Matott

The Levenberg-Marquardt algorithm is a hybrid numerical optimization method 
that initially uses the Steepest-Descent technique. However, since it is 
known that the Steepest-Descent algorithm converges very slowly near the 
optimum point, it is desirable to smoothly transition to a polynomial 
approximation method near the optimum. This implementation of the Levenberg 
algorithm is based upon the description/solution provided in the WinPEST 
user's manual, pages 9-42.

Version History
03-20-03    lsm   added copyright information and initial comments.
08-26-03    lsm   created version history field and updated comments.
08-17-04    lsm   RAM fragmentation fixes, metrics collection and reporting
                  Added support for user-requested program termination
01-11-05    lsm   Added algorithm metrics
01-01-07    lsm   Algorithm now uses abstract model base class (ModelABC).
******************************************************************************/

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

      // Define the sampling function used by the LM algorithm
      void WarmStart(void);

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

      // State of the solution loop in Optimize(), set up by a fresh start or restored from the checkpoints
      struct LoopState {
          std::vector<std::vector<double>> samples;                          // Samples to solve, or the solved Jacobian samples
          std::vector<bool> lockedParameters;                                // Parameters locked out of the Jacobian
          std::vector<std::vector<double>> jacobian;                         // Jacobian of each iteration
          std::vector<double> objectivesJacobian;                            // Objectives of the solved Jacobian samples
          std::vector<double> lowerValues;                                   // Lower bound of each parameter (transformed)
          std::vector<double> upperValues;                                   // Upper bound of each parameter (transformed)
          bool jacobianSolve = true;                                         // true: solve the samples next; false: go to the lambda search
          bool includesBasePoint = false;                                    // true: the last sample is the base point, solved with the samples
          bool continueIterations = true;                                    // false: the analysis is finished
      };

      // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2, ReadUtility and MathClass.
      std::vector<std::string> ParameterNames();                             // Names of the parameters, in the order of every vector
      void WriteCheckpointPending(const std::vector<std::vector<double>>& samples, const std::vector<bool>& lockedParameters,
                                  bool includesBasePoint);                   // Creates the checkpoint file of the current iteration
      void WriteCheckpointJacobian(const std::vector<std::vector<double>>& samples, const std::vector<double>& objectives,
                                   const std::vector<bool>& lockedParameters, const std::vector<double>& derivatives); // Appends the Jacobian
      void WriteCheckpointEvaluated(int iteration);                          // Appends the result of an iteration
      void WriteCheckpointComplete(int iteration);                           // Marks the file of the final iteration as the end of the analysis
      static std::optional<GmlCheckpoint> ReadCheckpointFile(const std::filesystem::path& file); // Reads one checkpoint file
      std::vector<GmlCheckpoint> ReadCheckpoints();                          // Reads the checkpoints of every iteration, up to the most recent usable one
      LoopState RestoreCheckpoints(const std::vector<GmlCheckpoint>& checkpoints); // Restores the analysis, reconciling changes to the setup

      // Warm start tracking variables
      bool m_bResumed = false;                                               // true: the analysis resumed from a checkpoint
      int m_ResumedIteration = -1;                                           // Iteration of the checkpoint the analysis resumed from
      GmlCheckpointStatus m_ResumedStatus = GmlCheckpointStatus::Pending;    // Status of the checkpoint the analysis resumed from
      int m_SolvesAtResume = 0;                                              // Model solves of the previous run
      int m_ResumedSolves = -1;                                              // Model solves needed to finish the resumed iteration (-1: none)
      int m_RecordedIteration = -1;                                          // Iteration already recorded in OstOutput0.txt by the previous run
      bool m_bCheckpointComplete = false;                                    // true: the latest checkpoint has been marked complete
      double m_InitialStepSize = 0.0;                                        // StepSize of the input file
      std::vector<std::string> m_WarmStartNotes;                             // Differences between the checkpoint and the current setup

      int m_Iteration = 0;
      int m_NumIterationMaximum = 0;

      double m_ObjectiveTolerance = INFINITY;
      double m_ObjectiveToleranceMaximum = 0;
     
      double m_StepSize = INFINITY;
      double m_StepSizeScaleFactor = 2;
      double m_StepToleranceMaximum = 0;

      int m_LambdasMinimum = 1;
      int m_DerivativeType = FIRST_FORWARD;

      //Configuration variables (to be input by user)
      /*double m_Lambda;    //Marquardt lambda
      double m_LamSF;     //Marquardt lamdba scale factor
      double m_Converge;  //obj.func. convergence value
      double m_RatioConv;  //lambda convergence val. associated with m_PhiRatio
      double m_RelRedConv; //lambda convergence val. associated with m_PhiRelRed
      int m_MaxLambdas; //maximum number of lambdas to try      
      int m_MaxIter;    //maximum number of iterations  
      int m_CurIter;    
      double m_MoveLimit; //max. param. adj. (fraction of overall range)
      bool m_bMS; //true if using GML-MS
      int m_NumMS; //number of multi-starts (for GML-MS)*/
      ParameterList * m_pList;
  
      /*double m_Alpha;     //Marquardt parameter
      double m_Beta;      //SF for the optimal length of the upgrade vector      
      double m_Phi;       //objective function value
      double m_BestSavedPhi;
      double m_PhiRatio;  //ratio of old and cur obj. function vals
      double m_PhiRelRed; //relative reduction in old and cur obj. func. vals*/
      
      //need four model backups for lamdba trials
      //m_pInitBkup = original model (before lambda trials)
      //m_pNonBkup  = model after non-ajusted lambda
      //m_pDecBkup  = model after decreased lambda
      //m_pIncBkup  = model after increased lambda
      //ModelBackup * m_pInitBkup;
      //ModelBackup * m_pNonBkup;
      //ModelBackup * m_pDecBkup;
      //ModelBackup * m_pIncBkup;
                  
      /*Unchangeable1DArray m_pResid; //vector of residuals (r)
      double * m_pUpgrade;  //upgrade vector (u)
      double * m_pTmpVec;   //temp. upgrade/parameter vector
      double * m_pGamma;    //gamma = Ju
      double ** m_pPbyP1;   //Temp. matrix, N = num. params
      double ** m_pPbyP2;   //Temp. matrix, N = num. params
      double ** m_pPbyO1;   //Temp. matrix, N = num. params, m = num. obs.
      double ** m_pPbyO2;   //Temp. matrix, N = num. params, m = num. obs.
      Unchangeable2DArray m_pJacob;   //Jacobian matrix (J)
      Unchangeable2DArray m_pJacobT;  //Transpose of Jacobian matrix (J)
      Unchangeable2DArray m_pJacobUW;  //Transpose of Jacobian matrix (J)
      double ** m_pScale;   //scaling matrix (S)      
      Unchangeable2DArray m_pNormal;  //normal matrix (JQJ)*/

      int m_NumParams;  //number of parameters
      int m_NumObs;     //number of observations

      //StatsClass * m_pStats; //statistics class


      //alg. metrics
      /*int m_NumIters;
      int m_NumEvals;
      int m_NumUprViols;
      int m_NumLwrViols;
      int m_NumMoveViols;*/ //move limit violations
}; 

void LEV_Program(int argc, StringType argv[]);
//void GMLMS_Program(int argc, StringType argv[]);

#endif /* LEVENBERG_ALGORITHM_H */

