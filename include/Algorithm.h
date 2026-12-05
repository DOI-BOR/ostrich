/******************************************************************************

The Model class encapsulates the interaction of the Ostrich optimization tools
with the externally executed groundwater modeling program. The class divides
model components into three groups: the parameter group, the observation group
and the objective function group. In addition to being able to execute the
groundwater model, the Model class provides Ostrich algorithms with access to
these groups.

******************************************************************************/
// TODO: Doc string

#ifndef ALGORITHM_H
#define ALGORITHM_H

// Include the MPI library
#include <mpi.h>

// Include C libraries. Remove after conversion
#include <cstring>

// Include C++ classes
#include <string>
#include <iostream>
#include <chrono>
#include <thread>
#include <filesystem>
#include <limits>
#include <vector>
#include <algorithm>

// Include custom classes
#include "MyHeaderInc.h"
#include "MyTypes.h"
#include "ReadUtility.h"
#include "WriteUtility2.h"
#include "ModelWorker.h"
#include "ObservationGroup.h"
#include "Observation.h"
#include "ResponseVarGroup.h"
#include "SurrogateParameterGroup.h"
#include "ParameterGroup.h"
#include "ParameterABC.h"
#include "TiedParamABC.h"
#include "GeomParamABC.h"
#include "FilePair.h"
#include "FileList.h"
#include "AccessConverter.h"
#include "NetCDFConverter.h"
#include "PumpAndTreat.h"
#include "DecisionModule.h"
#include "SuperMUSE.h"
#include "ParameterCorrection.h"
#include "GenConstrainedOpt.h"

#include "IsoParse.h"
#include "BoxCoxModel.h"
#include "Utility.h"
#include "Exception.h"
#include "SuperMuseUtility.h"


class Algorithm {
public:
    // Define constructors and destructors
    Algorithm();
    ~Algorithm() { DBG_PRINT("AlgorithmABC2::DTOR"); Destroy(); }
    void Destroy();

    // Solution variables
    bool m_bWarmStart = false;                                                      // Start the solution from a previously terminated run
    std::string m_ExecCmd;                                                          // Command used to solve the model
    bool m_bSolveOnPrimary = false;                                                 // Solve on the primary worker in addition to the secondary workers

    // Objective variables
    double m_BestObjective = std::numeric_limits<double>::infinity();              // Best objective
    std::vector<double> m_BestAlternative;                                          // Best alternative
    int m_NumSolves = 0;                                                            // Number of times the model has been solved

    // Defiine objective functions
    ObjectiveFunction* GetObjFuncPtr();
    double GetObjectiveFunctionValue() { return m_BestObjective; }                  // Gets the current best objective function value
    void SetObjectiveFunctionValue(double curVal) { m_BestObjective = curVal; }     // Sets the current best objective function value
    ObjFuncType GetObjectiveFunctionType() { return m_ObjFuncId; }                  // Gets the current object function type
    UnchangeableString GetObjectiveFunctionString();                                // Gets the string describing the current objective function

    void GetBestSingleObjective(const std::vector<double>& objectives, double& bestObjective, int& bestIndex); //  Gets the best objective function and index from a vector

    // Define public functions
    ObservationGroup* GetObsGroupPtr();                                             // Function to get the observation group pointer
    ParameterGroup* GetParamGroupPtr();                                             // Function to get the parameter group pointer
    void PerformParameterCorrections();                                             // Function to correct any parameters
    //void   CheckGlobalSensitivity(void);                                          // Function to check the gobal sensitivity
    int GetNumDigitsOfPrecision() { return m_Precision; }                           // Function to get the number of model precision digits

    // Expose functions to inheriting subclasses
    void ConfigureWorkers(const std::vector<int>& solveCounts);                     // Configure the workders for the solution
    void ManageSingleObjectiveIterations(const std::vector<std::vector<double>>& parameters, int startingIndex, int numberOfParameters,
                                         std::vector<double>& objectives);          // Solve using a single objective function
    void ManageMultiObjectiveIterations(const std::vector<std::vector<double>>& parameters, int startingIndex,
                                        std::vector<std::vector<double>>& objectives); // Solve using multiple objective functions
    void SetMultiObjective(int numberOfObjectives);                                 // Configure a multi-objective solution. Call before ConfigureWorkers().
    void SetResidualObjectives();                                                   // Configure solves that return one residual per observation. Call before ConfigureWorkers().
    int GetNumberOfObjectives() { return m_NumObjectives; }                         // Gets the number of objectives returned by each solve
    void TerminateWorkers();                                                        // Terminate all workers
    void ReceiveFinalReadySignals();                                                // Clears the ready signal each worker sends after it is terminated
    void BroadcastToWorkers(bool value);                                            // Shares a yes/no decision with every worker (see ModelWorker::ReceiveBroadcastFromPrimary)

    // Warm restart functions
    void WarmStart();                                                                                         // Function to warm start from a previous solution
    void FindPreviousBest(const std::vector<std::vector<std::vector<double>>>& previousSolves);               // Sets previous best solution from log files
    void AdjustPrimaryCounts(const std::vector<std::vector<std::vector<double>>>& previousSolves);            // Sets previous number of solves from log files
    std::vector<int> AdjustSecondaryCounts(const std::vector<std::vector<std::vector<double>>>& previousSolves); // Returns a vector for the solves per worker
    void UpdateCache(const std::vector<std::vector<std::vector<double>>>& previousSolves);                    // Updates solve cache information to prevent additional solves
    std::vector<int> RestorePreviousSolves();                                                                 // Restores the solve counts and cache from the OstModel files of a previous run
    std::vector<std::string> ParameterNames();                                                                // Parameter names, in the order of every vector

    // Shared math functions across algorithm implmentations
    double CalculateConvergence(double median);                                     // Provides a standard function for calculating population convergence

private:
    // Working directory information
    std::string m_DirPrefix;                                                        // Stem of the worker path without the rank

    // File information
    std::vector<std::vector<std::string>> fileListPairs;                            // File template/output pairs
    FileList* m_pFileCleanupList = nullptr;                                         // Files to cleanup after a run
    void AddToCleanupList(const std::string& fileName);                             // Adds a file to the cleanup list

    // Caching setup information
    bool m_bCaching = false;                                                        // Flag to indicate if caching should be enabled
    int m_NumCacheHits = 0;                                                         // Counter for the number of cache hits
    std::vector<std::vector<double>> m_CacheMembers;                                // Vector to keep track of the previously calculated alternatives
    std::vector<double> m_CacheObjectives;                                          // Objectives associated with each chace member
    std::vector<std::vector<double>> m_CacheMultiObjectives;                        // Objectives associated with each cache member (multi-objective)

    // Objective type information
    int m_ObjectiveType = single;                                                   // Objective type sent to the workers (single, multi or residuals)
    int m_NumObjectives = 1;                                                        // Number of objectives returned by each solve

    // Solution information
    int m_Precision = 6;                                                            // Precision that should be used unless otherwise specified
    ModelWorker m_primaryWorker;                                                    // ModelWorker slot if using solve on primary
    
    // Sensitivity information
    bool m_bCheckGlobalSens = false;                                                // Flag to indicate if sensitivity information should be calculated

    // Surrogate model information
    bool m_bUseSurrogates = false;                                                  // Flag to indicate if surrogate information should be used
    
    // Model preservation options
    bool m_bPreserveModelOutput = false;                                            // Preserve the output from each of the model runs
    std::filesystem::path  m_PreserveOutputCmd;                                     // Custom command to preserve the output from each model run
    
    bool m_bPreserveModelBest = false;                                              // Preserve the best solution from the analysis
    std::filesystem::path  m_PreserveBestCmd;                                       // Custom command to preserve best solution from the analysis

    // Model solution options
    bool m_bDiskless = false;                                                       // Flag  to indicate if diskless solution should be done
    
    // Objective information    
    bool m_bMultiObjProblem = false;                                                // Flag to indicate if multi-objective optimization should be used

    // Solution functions
    std::vector<std::vector<double>> CreateInitialSample(int sampleSize);           // Function to create an initial sample
    std::vector<std::vector<double>> CreateSample(int sampleSize);                  // Function to create a sample for subsquent iterations
    void Optimize();                                                                // Function to call the algorithm in optimization mode
    void Calibrate();                                                               // Function to call the algorithm in LS fitting mode
    void AddDatabase(DatabaseABC* pDbase);                                          // Function to output to a database
    void ManagePreserveBest(double& solutionObjective, double alternativeObjective, MPI_Status mpiStatus); // Function to preserve model solves
    std::vector<double> AddTiedParametersToAlternative(const std::vector<double>& parameters);             // Appends tied parameters onto alternative vector

    // MPI communication functions
    void ConfigureWorkerDirectory(int workerRank);
    void ConfigureWorkerSolveCommand(int workerRank);
    void ConfigureWorkerArchiveCommand(int workerRank, bool bMPI);
    void ConfigureWorkerExtraFiles(int workerRank, bool bMPI);
    void ConfigureWorkerFilePairs(int workerRank, bool bMPI);
    void ConfigureWorkerObservations(int workerRank, bool bMPI);
    void ConfigureWorkerParameterGroups(int workerRank, bool mMPI);
    void ConfigureSolveCounts(int workerRank, bool bMPI, int solves);
    void ConfigureObjectiveType(int workerRank, bool bMPI);
    void StoreMultiObjectiveResult(const std::vector<std::vector<double>>& parameters, std::vector<std::vector<double>>& objectives,
                                   int alternativeIndex, std::vector<double> result); // Stores a multi-objective result and updates the cache

    void SendWorkerContinue(int workerRank, bool workerContinue);
    void SendWorkerPreserveBest(int workerRank, bool preserveModel);
    void SendWorkerParameters(int workerRank, int alternativeIndex, const std::vector<double>& parameters);

    void ReceiveWorkerPreserveBest();


protected:
    // Set the default groups for the class
    ObjFuncType m_ObjFuncId = OBJ_FUNC_WSSE;                                        // Objective function type
    ObservationGroup* m_pObsGroup = nullptr;                                        // Observation group
    ObjectiveFunction* m_pObjFunc = nullptr;                                        // Objective function
    ParameterGroup* m_pParamGroup = nullptr;                                        // Parameter group
    DecisionModule* m_pDecision = nullptr;                                          // Decision module
    ParameterCorrection* m_pParameterCorrection = nullptr;                          // Parameter correction
    //TelescopeType m_Telescope;                                                    // Telescoping bounds strategy


//protected: //can be called by DecisionModule
//    double StdExecute(double viol);
//    friend class DecisionModule;

//protected: //can be called by SuperMUSE class
//    double GatherTask(char* pDir);
//    friend class SuperMUSE;
}; /* end class Model */

/******************************************************************************
class SurrogateModel

******************************************************************************/
/*class SurrogateModel : public AlgorithmABC2 {
public:
    SurrogateModel(UnmoveableString pFileName, AlgorithmABC2* pComplex, char* pType);
    ~SurrogateModel(void) { DBG_PRINT("SurrogateModel::DTOR"); Destroy(); }
    void Destroy(void);

    //retrieve member variables
    ObservationGroup* GetObsGroupPtr(void);
    ParameterGroup* GetParamGroupPtr(void) { return NULL; }
    ObjectiveFunction* GetObjFuncPtr(void);
    double GetObjectiveFunctionValue(void) { return m_CurObjFuncVal; }
    void SetObjectiveFunctionValue(double curVal) { m_CurObjFuncVal = curVal; }
    int                 GetCounter(void);
    ObjFuncType GetObjectiveFunctionType(void) { return m_ObjFuncId; }
    UnchangeableString GetObjectiveFunctionString(void);
    UnchangeableString GetModelStr(void) { return m_ExecCmd; }

    SurrogateParameterGroup* GetSurrogateParamGroupPtr(void);
    int GetNumDigitsOfPrecision(void) { return 6; }
    bool CheckWarmStart(void) { return false; }

    //misc. member functions     
    double Execute(void);
    void Execute(double* pF, int nObj) { return; }
    void Write(double objFuncVal);
    void SaveBest(int id) { return; }
    TelescopeType GetTelescopingStrategy(void) { return TSCOPE_NONE; }
    void PerformParameterCorrections(void) { return; }

private:
    ObjFuncType         m_ObjFuncId;
    ObservationGroup* m_pObsGroup;
    ObjectiveFunction* m_pObjFunc;
    SurrogateParameterGroup* m_pParamGroup;

    FilePair* m_FileList;
    int m_NumSolves;
    StringType  m_ExecCmd;
    StringType  m_pTypeStr;
    double m_CurObjFuncVal;

    void SetCmdToExecModel(IroncladString cmd);
    void AddFilePair(FilePair* pFilePair);
}; /* end class SurrogateModel */
#endif 

