#ifndef MODEL_H
#define MODEL_H

// Include C++ classes
#include <cstdio>                                                                // std::FILE, used by the writers of the parameter and observation groups
#include <memory>                                                                // std::unique_ptr, for the groups and lists owned by the model
#include <string>                                                                // std::string
#include <string_view>                                                           // std::string_view, for WriteText()
#include <vector>                                                                // std::vector

// Include custom classes
#include "MyHeaderInc.h"
#include "ModelABC.h"                                                            // Parent class

// Forward declarations of the classes the model holds or passes around
class ObservationGroup;                                                          // Observations and their computed values
class ParameterGroup;                                                            // Parameters being calibrated or optimized
class ObjectiveFunction;                                                         // Objective function (WSSE, SAWE, PATO, GCOP or user-defined)
class DecisionModule;                                                            // Surrogate model manager
class SuperMUSE;                                                                 // EPA SuperMUSE cluster interface
class FilePair;                                                                  // Template file and the model input file written from it
class FileList;                                                                  // List of file names to clean up
class DatabaseABC;                                                               // Model database converter
class SurrogateParameterGroup;                                                   // Parameters of a surrogate model
class ParameterCorrection;                                                       // Corrections applied to the parameters
class ConfigFile;                                                                // Ostrich input file held in memory (ReadUtility.h)

/**************************************************************************************************************************************************************
class Model

The standard (complex) model.

Ownership: the parameter, observation and objective function groups, the file pair list and the cleanup list are owned by the model and released when it
is destroyed. The pointers returned by the Get...Ptr() functions remain owned by the model. The database list is the one exception; see m_DbaseList.
**************************************************************************************************************************************************************/
class Model : public ModelABC {
public:
    // Define constructors and destructors
    Model();                                                                     // Reads the model settings from the Ostrich input file
    ~Model();                                                                    // Defined in the source file, where the owned classes are complete
    void Destroy();                                                              // Releases everything the model owns; safe to call more than once

    // Access to the groups held by the model
    ObservationGroup* GetObsGroupPtr();
    ParameterGroup* GetParamGroupPtr();
    ObjectiveFunction* GetObjFuncPtr();

    // Objective function value of the latest evaluation
    double GetObjectiveFunctionValue() { return m_CurObjFuncVal; }
    void SetObjFuncVal(double curVal) { m_CurObjFuncVal = curVal; }

    // Number of model evaluations
    int GetCounter();
    void SetCounter(int count);                                                  // A count of zero restarts the OstModel output file

    // Names of the objective function and of the model command
    ObjFuncType GetObjFuncId() { return m_ObjFuncId; }
    UnchangeableString GetObjFuncStr();
    UnchangeableString GetModelStr() { return m_ExecCmd.c_str(); }

    // Model execution
    double Execute();                                                            // Single objective
    double Execute(double viol);                                                 // Adds a penalty for violating the parameter bounds
    void Execute(double* pF, int nObj);                                          // Multi-objective; pF must hold nObj values
    void PerformParameterCorrections();
    void CheckGlobalSensitivity();                                               // Excludes parameters and observations that never change

    // Output and bookkeeping
    void Write(double objFuncVal);                                               // Appends the latest evaluation to OstModel<rank>.txt
    void WriteMetrics(std::FILE* pFile);
    void Bookkeep(bool bFinal);                                                  // Totals the evaluation counts of all processors
    int GetNumDigitsOfPrecision() { return m_Precision; }
    bool CheckWarmStart() { return m_bWarmStart; }
    bool CheckCache(double* val);                                                // Looks up the current parameters in OstModel0.txt
    FilePair* GetFilePairs() { return m_FileList.get(); }

    // Saving and preserving model output
    void SaveBest(int id);                                                       // Runs the PreserveBestModel script
    void PreserveModel(int rank, int trial, int counter, IroncladString ofcat);  // Archives the output of the latest run
    TelescopeType GetTelescopingStrategy() { return m_Telescope; }

private:
    /*--------------------------------------------------------------------------------------------------------------------------------------------------------
    File handles

    The parameter, observation and response variable groups write their output through a C stdio FILE*. A FileHandle owns such a FILE* and closes it
    automatically when it goes out of scope, so the model cannot leak an open file.

    These are declared inside the class because the shared versions (FileHandle, OpenFileHandle and WriteText in WriteUtility2.h) are part of a separate
    change. Names declared in the class take priority over global ones inside Model's member functions, so these do not clash once that change is merged;
    they can then be deleted in favor of the shared versions.
    --------------------------------------------------------------------------------------------------------------------------------------------------------*/
    struct FileCloser {
        // Close the file, if it was opened, when the owning FileHandle goes out of scope
        void operator()(std::FILE* pFile) const {
            if (pFile != nullptr) {
                std::fclose(pFile);
            }
        }
    };
    using FileHandle = std::unique_ptr<std::FILE, FileCloser>;

    static FileHandle OpenFileHandle(const std::string& fileName, const char* mode); // Opens a file; the handle is empty if it cannot be opened
    static void WriteText(std::FILE* pFile, std::string_view text);              // Writes text to an open file (does nothing for an empty handle)

    /*--------------------------------------------------------------------------------------------------------------------------------------------------------
    Owned groups and lists
    --------------------------------------------------------------------------------------------------------------------------------------------------------*/
    std::unique_ptr<ObservationGroup> m_pObsGroup;                               // Observations; only created for the WSSE and SAWE objectives
    std::unique_ptr<ObjectiveFunction> m_pObjFunc;                               // Objective function
    std::unique_ptr<ParameterGroup> m_pParamGroup;                               // Parameters being calibrated or optimized
    std::unique_ptr<DecisionModule> m_pDecision;                                 // Surrogate model manager; only created for the surrogate approach
    std::unique_ptr<ParameterCorrection> m_pParameterCorrection;                 // Optional corrections applied to the parameters
    std::unique_ptr<FilePair> m_FileList;                                        // Head of the linked list of template/model input file pairs
    std::unique_ptr<FileList> m_pFileCleanupList;                                // Files removed from the model subdirectory at the end of the run

    // Head of the linked list of database conversions. This list is NOT owned: the converters' Destroy() deletes 'this' from inside their destructors,
    // so deleting a converter recurses until the stack overflows. It can become owned once those classes free their lists safely.
    DatabaseABC* m_DbaseList = nullptr;

    /*--------------------------------------------------------------------------------------------------------------------------------------------------------
    Settings read from the input file
    --------------------------------------------------------------------------------------------------------------------------------------------------------*/
    ObjFuncType m_ObjFuncId = OBJ_FUNC_WSSE;                                     // Objective function (ObjectiveFunction setting)
    TelescopeType m_Telescope = TSCOPE_NONE;                                     // Telescoping bounds strategy (TelescopingStrategy setting)
    int m_Precision = 6;                                                         // Digits of precision in I/O (NumDigitsOfPrecision setting)
    std::string m_ExecCmd;                                                       // Shell command, or internal model call such as "Isotherm()"
    std::string m_SaveCmd;                                                       // Command run when a new best solution is found; empty if none
    std::string m_PreserveCmd;                                                   // User script that preserves model output; empty for the built-in option
    std::string m_DirPrefix = ".";                                               // Model subdirectory, without the processor rank; "." for none
    bool m_InternalModel = false;                                                // true if the model is an internal function call
    bool m_bCheckGlobalSens = false;                                             // CheckSensitivities setting
    bool m_bUseSurrogates = false;                                               // SurrogateApproach setting
    bool m_bSave = false;                                                        // true if a PreserveBestModel script was given
    bool m_bWarmStart = false;                                                   // OstrichWarmStart setting
    bool m_bCaching = false;                                                     // OstrichCaching setting
    bool m_bPreserveModelOutput = false;                                         // PreserveModelOutput setting
    bool m_bDiskless = false;                                                    // DisklessModel setting
    bool m_bMultiObjProblem = false;                                             // true if the objective function has more than one objective

    /*--------------------------------------------------------------------------------------------------------------------------------------------------------
    Run state
    --------------------------------------------------------------------------------------------------------------------------------------------------------*/
    int m_Counter = 0;                                                           // Number of model evaluations
    int m_NumCacheHits = 0;                                                      // Evaluations answered from OstModel0.txt
    bool m_firstCall = true;                                                     // true until the OstModel file heading is written
    double m_CurObjFuncVal = 0.00;                                               // Objective of the latest evaluation
    std::vector<double> m_CurMultiObjF;                                          // Objectives of the latest multi-objective evaluation

    /*--------------------------------------------------------------------------------------------------------------------------------------------------------
    Steps of the constructor, called in this order
    --------------------------------------------------------------------------------------------------------------------------------------------------------*/
    std::string ReadModelDirectory(ConfigFile& config);                          // Returns the model directory of this processor ("." if none)
    void ReadModelExecutable(ConfigFile& config, const std::string& modelDir);
    void ReadFilePairs(ConfigFile& config, const std::string& modelDir);
    void ReadExtraFiles(ConfigFile& config, const std::string& modelDir);
    void ReadExtraDirs(ConfigFile& config, const std::string& modelDir);
    bool ReadSettings(ConfigFile& config, const std::string& modelDir);          // Flags and scripts; returns true if SuperMUSE was enabled
    void ReadDatabases();
    void CreateGroups(bool bBoxCox, double boxCoxValue);                         // Parameter and observation groups and the objective function

    /*--------------------------------------------------------------------------------------------------------------------------------------------------------
    Helpers used during execution
    --------------------------------------------------------------------------------------------------------------------------------------------------------*/
    void AddFilePair(FilePair* pFilePair);                                       // Takes ownership of the file pair
    void AddDatabase(DatabaseABC* pDbase);                                       // Does not take ownership; see m_DbaseList
    void SubstituteParameters();                                                 // Writes the parameter values into the model input files
    void ReadDatabaseResponses();                                                // Converts the model output databases to text
    void RunInternalModel();                                                     // Calls the internal model named by m_ExecCmd
    double DisklessExecute();
    UnchangeableString GetObjFuncCategory(double* pF, int nObj);                 // Category passed to the PreserveModelOutput script

protected: // Can be called by DecisionModule
    double StdExecute(double viol);
    friend class DecisionModule;

protected: // Can be called by SuperMUSE class
    double GatherTask(char* pDir);
    friend class SuperMUSE;
}; /* end class Model */

/**************************************************************************************************************************************************************
class SurrogateModel

A cheaper stand-in for the complex model, used by the surrogate approach. 
**************************************************************************************************************************************************************/
class SurrogateModel : public ModelABC {
public:
    // Define constructors and destructors
    SurrogateModel(UnmoveableString pFileName, ModelABC* pComplex, char* pType);
    ~SurrogateModel() { DBG_PRINT("SurrogateModel::DTOR"); Destroy(); }
    void Destroy();

    // Access to the groups held by the surrogate (it has no regular parameter group)
    ObservationGroup* GetObsGroupPtr();
    ParameterGroup* GetParamGroupPtr() { return nullptr; }
    ObjectiveFunction* GetObjFuncPtr();
    SurrogateParameterGroup* GetSurrogateParamGroupPtr();

    // Objective function value of the latest evaluation
    double GetObjectiveFunctionValue() { return m_CurObjFuncVal; }
    void SetObjFuncVal(double curVal) { m_CurObjFuncVal = curVal; }

    // Counters and names
    int GetCounter();
    ObjFuncType GetObjFuncId() { return m_ObjFuncId; }
    UnchangeableString GetObjFuncStr();
    UnchangeableString GetModelStr() { return m_ExecCmd; }

    // Settings that do not apply to a surrogate: these do nothing, or return the default
    void Bookkeep(bool /*bFinal*/) {}                                            // No parallel bookkeeping
    int GetNumDigitsOfPrecision() { return 6; }                                  // Default precision
    bool CheckWarmStart() { return false; }                                      // No warm start
    void SaveBest(int /*id*/) {}                                                 // No best-model script
    TelescopeType GetTelescopingStrategy() { return TSCOPE_NONE; }               // No telescoping
    void PerformParameterCorrections() {}                                        // No corrections

    // Model execution and output
    double Execute();
    void Execute(double* /*pF*/, int /*nObj*/) {}                                // Multi-objective runs are not supported by surrogates
    void Write(double objFuncVal);
    void WriteMetrics(std::FILE* pFile);

private:
    // Groups and settings (legacy raw pointers, owned by the surrogate)
    ObjFuncType m_ObjFuncId;
    ObservationGroup* m_pObsGroup;
    ObjectiveFunction* m_pObjFunc;
    SurrogateParameterGroup* m_pParamGroup;
    FilePair* m_FileList;

    // Run state and command strings
    int m_Counter;
    StringType m_ExecCmd;
    StringType m_pTypeStr;
    double m_CurObjFuncVal;

    // Construction helpers
    void SetCmdToExecModel(IroncladString cmd);
    void AddFilePair(FilePair* pFilePair);
}; /* end class SurrogateModel */

#endif /* MODEL_H */
