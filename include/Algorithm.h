/**************************************************************************************************************************************************************
Algorithm

Base class of every search and analysis program. It owns the parts of an analysis that do not depend on the algorithm: the parameters, the observations, the
objective function, the model setup read from the input file, and the workers that solve the model.

Parameter alternatives are always vectors of the transformed values of the adjustable parameters, in the order of the parameter group. Tied parameters are
added just before an alternative is sent to a worker.
**************************************************************************************************************************************************************/

#ifndef ALGORITHM_H
#define ALGORITHM_H

// Include the MPI library
#include <mpi.h>

// Include C libraries. Remove after conversion
#include <cstring>

// Include C++ classes
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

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
    //=========================================================================================================================================================
    // Construction
    //=========================================================================================================================================================
    Algorithm();                                                                    // Reads the model setup from the input file
    ~Algorithm() { DBG_PRINT("AlgorithmABC2::DTOR"); Destroy(); }
    void Destroy();                                                                 // Frees the model components

    //=========================================================================================================================================================
    // Analysis state, shared with the subclasses
    //=========================================================================================================================================================
    // Settings read from the input file
    bool m_bWarmStart = false;                                                      // Start the solution from a previously terminated run
    std::string m_ExecCmd;                                                          // Command used to solve the model
    bool m_bSolveOnPrimary = false;                                                 // Solve on the primary worker in addition to the secondary workers

    // Progress of the analysis
    double m_BestObjective = std::numeric_limits<double>::infinity();              // Best objective found so far
    std::vector<double> m_BestAlternative;                                          // Alternative (transformed parameter values) of the best objective
    int m_NumSolves = 0;                                                            // Number of times the model has been solved

    //=========================================================================================================================================================
    // Model components
    //=========================================================================================================================================================
    ObservationGroup* GetObsGroupPtr();                                             // Gets the observation group
    ParameterGroup* GetParamGroupPtr();                                             // Gets the parameter group
    ObjectiveFunction* GetObjFuncPtr();                                             // Gets the objective function
    void PerformParameterCorrections();                                             // Applies the parameter corrections, if any are defined
    int GetNumDigitsOfPrecision() { return m_Precision; }                           // Gets the number of digits used when writing values
    int GetNumObservations();                                                       // Number of observations (0 if now observation groups)

    //=========================================================================================================================================================
    // Objective function
    //=========================================================================================================================================================
    double GetObjectiveFunctionValue() { return m_BestObjective; }                  // Gets the current best objective function value
    void SetObjectiveFunctionValue(double curVal) { m_BestObjective = curVal; }     // Sets the current best objective function value
    ObjFuncType GetObjectiveFunctionType() { return m_ObjFuncId; }                  // Gets the objective function type
    UnchangeableString GetObjectiveFunctionString();                                // Gets the string describing the objective function

    // Finds the lowest objective of a set of alternatives, and its index
    void GetBestSingleObjective(const std::vector<double>& objectives, double& bestObjective, int& bestIndex);

    // Measures how close a population is to the best objective, from the median objective of the population
    double CalculateConvergence(double median);

    //=========================================================================================================================================================
    // Worker setup and shutdown
    //=========================================================================================================================================================
    // What each solve returns. The default is one objective; call one of these before ConfigureWorkers() to change it.
    void SetMultiObjective(int numberOfObjectives);                                 // One objective per observation group (multi-objective algorithms)
    void SetResidualObjectives();                                                   // One weighted residual per observation (regression statistics)
    int GetNumberOfObjectives() { return m_NumObjectives; }                         // Gets the number of objectives returned by each solve

    // Sends the model setup to every worker. solveCounts holds the number of solves each worker (by rank) has already made, nonzero only when warm starting.
    void ConfigureWorkers(const std::vector<int>& solveCounts);

    void TerminateWorkers();                                                        // Tells every secondary worker that the analysis is over
    void ReceiveFinalReadySignals();                                                // Clears the ready signal each worker sends after it is terminated
    void BroadcastToWorkers(bool value);                                            // Shares a yes/no decision with every worker (see ModelWorker::ReceiveBroadcastFromPrimary)

    //=========================================================================================================================================================
    // Solving alternatives
    //
    // Both functions solve parameters[startingIndex] onward. An empty alternative is not solved and receives infinite objectives. Alternatives already in the
    // cache (if caching is enabled) are not solved again.
    //=========================================================================================================================================================
    // Solves each alternative and stores its objective in objectives (same index as the alternative). numberOfParameters is not used.
    void ManageSingleObjectiveIterations(const std::vector<std::vector<double>>& parameters, int startingIndex, int numberOfParameters,
                                         std::vector<double>& objectives);

    // Solves each alternative and stores its vector of objectives in objectives. Requires SetMultiObjective() or SetResidualObjectives().
    void ManageMultiObjectiveIterations(const std::vector<std::vector<double>>& parameters, int startingIndex,
                                        std::vector<std::vector<double>>& objectives);

    //=========================================================================================================================================================
    // Warm start
    //
    // The previous solves come from the OstModel files of the previous run (see ReadWorkerFiles()). They are indexed [worker][solve][value], and each solve
    // holds the solve number, the objective and then the parameter values.
    //=========================================================================================================================================================
    std::vector<int> RestorePreviousSolves();                                                                 // Restores the solve counts and cache from the OstModel files of a previous run
    void FindPreviousBest(const std::vector<std::vector<std::vector<double>>>& previousSolves);               // Sets the best objective and alternative from the previous solves
    void AdjustPrimaryCounts(const std::vector<std::vector<std::vector<double>>>& previousSolves);            // Sets the total number of solves from the previous solves
    std::vector<int> AdjustSecondaryCounts(const std::vector<std::vector<std::vector<double>>>& previousSolves); // Returns the number of previous solves of each worker
    void UpdateCache(const std::vector<std::vector<std::vector<double>>>& previousSolves);                    // Loads the previous solves into the cache
    std::vector<std::string> ParameterNames();                                                                // Parameter names, in the order of every alternative

protected:
    //=========================================================================================================================================================
    // Model components, created by the constructor
    //=========================================================================================================================================================
    ObjFuncType m_ObjFuncId = OBJ_FUNC_WSSE;                                        // Objective function type
    ObservationGroup* m_pObsGroup = nullptr;                                        // Observation group
    ObjectiveFunction* m_pObjFunc = nullptr;                                        // Objective function
    ParameterGroup* m_pParamGroup = nullptr;                                        // Parameter group
    DecisionModule* m_pDecision = nullptr;                                          // Decision module (surrogate models; not yet re-enabled)
    ParameterCorrection* m_pParameterCorrection = nullptr;                          // Parameter correction (not yet re-enabled)
    //TelescopeType m_Telescope;                                                    // Telescoping bounds strategy (not yet re-enabled)

private:
    //=========================================================================================================================================================
    // Reading the input file (called by the constructor, in this order)
    //=========================================================================================================================================================
    void ReadModelSubdirectory(ConfigFile& config, UnmoveableString exeDirName);   // ModelSubdir
    void ReadModelExecutable(ConfigFile& config);                                   // ModelExecutable
    void ReadFilePairs(ConfigFile& config);                                         // BeginFilePairs ... EndFilePairs
    void ReadExtraFiles(ConfigFile& config);                                        // BeginExtraFiles ... EndExtraFiles
    void ReadExtraDirectories(ConfigFile& config, UnmoveableString exeDirName);    // BeginExtraDirs ... EndExtraDirs
    void ReadSolutionOptions(ConfigFile& config);                                   // DisklessModel, SolveOnPrimary, PreserveBestModel, ObjectiveFunction, ...
    void CreateModelComponents();                                                   // Creates the parameter group, observation group and objective function

    // Reads a PreserveBestModel or PreserveModelOutput setting: yes, no, or the path of a script that preserves the model
    void ReadPreserveSetting(ConfigFile& config, std::string_view keyword, std::string_view description, bool& enabled, std::filesystem::path& command);

    void AddToCleanupList(const std::string& fileName);                             // Adds a file to the list of extra files

    //=========================================================================================================================================================
    // Model setup, read from the input file
    //=========================================================================================================================================================
    std::string m_DirPrefix;                                                        // Stem of the worker directory, without the rank
    std::vector<std::vector<std::string>> fileListPairs;                            // File pairs: the template file, then the model input file it creates
    FileList* m_pFileCleanupList = nullptr;                                         // Extra files copied to each worker directory
    int m_Precision = 6;                                                            // Number of digits used when writing values

    // Model preservation options
    bool m_bPreserveModelOutput = false;                                            // Preserve the output of every model solve
    std::filesystem::path m_PreserveOutputCmd;                                      // Custom script that preserves the output of a model solve
    bool m_bPreserveModelBest = false;                                              // Preserve the model of the best solution
    std::filesystem::path m_PreserveBestCmd;                                        // Custom script that preserves the model of the best solution

    // Options read but not yet re-enabled
    bool m_bDiskless = false;                                                       // Solve the model in memory (diskless)
    bool m_bMultiObjProblem = false;                                                // The objective function has more than one objective
    bool m_bCheckGlobalSens = false;                                                // Check the global sensitivity of the parameters and observations
    bool m_bUseSurrogates = false;                                                  // Use surrogate models
    //void CheckGlobalSensitivity(void);                                            // Checks the global sensitivity (see the end of Algorithm.cpp)

    //=========================================================================================================================================================
    // What each solve returns
    //=========================================================================================================================================================
    int m_ObjectiveType = single;                                                   // Objective type sent to the workers (single, multi or residuals)
    int m_NumObjectives = 1;                                                        // Number of objectives returned by each solve

    //=========================================================================================================================================================
    // Cache of solved alternatives
    //
    // Entry i of m_CacheMembers was solved with the objective m_CacheObjectives[i] (single objective) or m_CacheMultiObjectives[i] (several objectives).
    //=========================================================================================================================================================
    bool m_bCaching = false;                                                        // Check the cache before solving an alternative
    int m_NumCacheHits = 0;                                                         // Number of alternatives found in the cache
    std::vector<std::vector<double>> m_CacheMembers;                                // Alternatives that have been solved
    std::vector<double> m_CacheObjectives;                                          // Objective of each cache member (single objective)
    std::vector<std::vector<double>> m_CacheMultiObjectives;                        // Objectives of each cache member (several objectives)

    std::optional<std::size_t> FindInCache(const std::vector<double>& alternative); // Position of an alternative in the cache, if present
    void CacheSingleObjectiveResult(const std::vector<double>& alternative, double objective); // Adds a single objective result to the cache
    void StoreMultiObjectiveResult(const std::vector<std::vector<double>>& parameters, std::vector<std::vector<double>>& objectives,
                                   int alternativeIndex, std::vector<double> result); // Stores a multi-objective result and adds it to the cache

    //=========================================================================================================================================================
    // Worker configuration (sent once, by ConfigureWorkers())
    //
    // Each function either sends its part of the setup to a secondary worker over MPI (bMPI true) or sets it directly into the primary worker (bMPI false).
    //=========================================================================================================================================================
    ModelWorker m_primaryWorker;                                                    // Worker used to solve on the primary process, when SolveOnPrimary is enabled

    void ConfigureWorker(int workerRank, bool bMPI, int solves);                   // Sends the full model setup to one worker
    void ConfigureWorkerDirectory(int workerRank, bool bMPI);                       // Worker directory stem
    void ConfigureWorkerSolveCommand(int workerRank, bool bMPI);                    // Model executable
    void ConfigureWorkerArchiveCommand(int workerRank, bool bMPI);                  // Model preservation options
    void ConfigureWorkerExtraFiles(int workerRank, bool bMPI);                      // Extra files
    void ConfigureWorkerFilePairs(int workerRank, bool bMPI);                       // File pairs
    void ConfigureWorkerObservations(int workerRank, bool bMPI);                    // Observations
    void ConfigureWorkerParameterGroups(int workerRank, bool bMPI);                 // Parameters, including tied parameters
    void ConfigureSolveCounts(int workerRank, bool bMPI, int solves);               // Number of previous solves
    void ConfigureObjectiveType(int workerRank, bool bMPI);                         // What each solve returns

    //=========================================================================================================================================================
    // Handing out alternatives and collecting results
    //=========================================================================================================================================================
    // Called with each result message received from a secondary worker: the alternative index, then its objectives
    using WorkerResultHandler = std::function<void(const std::vector<double>& message, const MPI_Status& status)>;

    // Called to solve one alternative (by index) on the primary worker
    using PrimarySolveHandler = std::function<void(int alternativeIndex)>;

    // Hands the alternatives to the workers as they become free and collects every result. Shared by both Manage...Iterations() functions.
    void DispatchAlternatives(const std::vector<std::vector<double>>& parameters, const std::vector<int>& indicesToSolve, int messageSize,
                              const WorkerResultHandler& storeWorkerResult, const PrimarySolveHandler& solveOnPrimary);

    void SendAlternativeToWorker(int workerRank, int alternativeIndex, const std::vector<double>& alternative); // Sends one alternative to a free worker
    std::vector<double> AddTiedParametersToAlternative(const std::vector<double>& parameters);  // Appends the tied parameter values to an alternative

    // Messages to and from a single secondary worker
    void SendWorkerContinue(int workerRank, bool workerContinue);                   // Tells a worker to continue (true) or stop (false)
    void SendWorkerParameters(int workerRank, int alternativeIndex, const std::vector<double>& parameters); // Sends the parameter values to solve
    void SendWorkerPreserveBest(int workerRank, bool preserveModel);                // Tells a worker if it should preserve its model as the best
    void ReceiveWorkerPreserveBest();                                               // Waits for a worker to finish preserving its model

    // Preserves the model of a secondary worker if its objective improves on solutionObjective (which is then updated)
    void ManagePreserveBest(double& solutionObjective, double alternativeObjective, MPI_Status mpiStatus);
};


/**************************************************************************************************************************************************************
Reference: the legacy SurrogateModel interface, kept for when surrogate models are re-enabled. It is not compiled.
**************************************************************************************************************************************************************/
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
}; */
#endif /* ALGORITHM_H */
