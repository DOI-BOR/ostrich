/**************************************************************************************************************************************************************
File      : Model.h
Author    : L. Shawn Matott and Vijaykumar Raghavan
Copyright : 2003, L. Shawn Matott and Vijaykumar Raghavan

The Model class encapsulates the interaction of the Ostrich optimization tools with the externally executed groundwater modeling program. The class divides
model components into three groups: the parameter group, the observation group and the objective function group. In addition to being able to execute the
groundwater model, the Model class provides Ostrich algorithms with access to these groups.

Version History
03-09-03    lsm   added copyright information and initial comments.
08-20-03    lsm   created version history field and updated comments.
03-05-04    lsm   added parallel model execution, GetObjFuncStr()
03-24-04    lsm   added internal model option
08-17-04    lsm   RAM fragmentation fixes, metrics collection and reporting. Added template file check, added support for PATO.
01-01-07    lsm   Added a ModelABC and created two Model sub-classes: a standard Model class and the SurrogateModel class.
07-16-07    lsm   Added support for the EPA SuperMUSE cluster
**************************************************************************************************************************************************************/
#ifndef MODEL_H
#define MODEL_H

// Include C++ classes
#include <cstdio>                                                                // std::FILE, for the writers shared with the parameter and observation groups
#include <memory>                                                                // std::unique_ptr, for the owned groups and lists
#include <string>                                                                // std::string
#include <vector>                                                                // std::vector

// Include custom classes
#include "MyHeaderInc.h"
#include "ModelABC.h"                                                            // Parent class

// Forward declarations
class ObservationGroup;
class ParameterGroup;
class ObjectiveFunction;
class DecisionModule;
class SuperMUSE;
class FilePair;
class FileList;
class DatabaseABC;
class SurrogateParameterGroup;
class ParameterCorrection;

/**************************************************************************************************************************************************************
class Model

The standard (complex) model. The parameter, observation and objective function groups, the file pair list and the cleanup list are owned by the model
(see m_DbaseList for the database list); the pointers returned by the Get...Ptr() functions remain owned by the model.
**************************************************************************************************************************************************************/
class Model : public ModelABC {
public:
    // Define constructors and destructors
    Model();
    ~Model();                                                                    // Defined in the source file, where the owned classes are complete
    void Destroy();

    // Retrieve member variables
    ObservationGroup* GetObsGroupPtr();
    ParameterGroup* GetParamGroupPtr();
    ObjectiveFunction* GetObjFuncPtr();
    double GetObjectiveFunctionValue() { return m_CurObjFuncVal; }
    void SetObjFuncVal(double curVal) { m_CurObjFuncVal = curVal; }
    int GetCounter();
    void SetCounter(int count);
    ObjFuncType GetObjFuncId() { return m_ObjFuncId; }
    UnchangeableString GetObjFuncStr();
    UnchangeableString GetModelStr() { return m_ExecCmd.c_str(); }
    void PerformParameterCorrections();

    // Model execution
    double Execute();
    double Execute(double viol);                                                 // Includes parameter bounds violations in the objective function
    void Execute(double* pF, int nObj);                                          // Multi-objective; pF must hold nObj values
    void CheckGlobalSensitivity();

    // Output and bookkeeping
    void Write(double objFuncVal);
    void WriteMetrics(std::FILE* pFile);
    void Bookkeep(bool bFinal);
    int GetNumDigitsOfPrecision() { return m_Precision; }
    bool CheckWarmStart() { return m_bWarmStart; }
    bool CheckCache(double* val);                                                // Looks up the current parameters in OstModel0.txt
    FilePair* GetFilePairs() { return m_FileList.get(); }
    void SaveBest(int id);
    void PreserveModel(int rank, int trial, int counter, IroncladString ofcat);
    TelescopeType GetTelescopingStrategy() { return m_Telescope; }

private:
    // Owned groups and lists
    std::unique_ptr<ObservationGroup> m_pObsGroup;
    std::unique_ptr<ObjectiveFunction> m_pObjFunc;
    std::unique_ptr<ParameterGroup> m_pParamGroup;
    std::unique_ptr<DecisionModule> m_pDecision;
    std::unique_ptr<ParameterCorrection> m_pParameterCorrection;
    std::unique_ptr<FilePair> m_FileList;                                        // Head of the linked list of template/model file pairs
    std::unique_ptr<FileList> m_pFileCleanupList;                                // Files removed from the model subdirectory at the end of the run

    // Head of the linked list of database conversions. Not owned: the converters' Destroy() deletes 'this' from within their destructors, so deleting
    // a converter recurses until the stack overflows. The list is released once those classes own their lists safely.
    DatabaseABC* m_DbaseList = nullptr;

    // Settings read from the input file
    ObjFuncType m_ObjFuncId = OBJ_FUNC_WSSE;
    TelescopeType m_Telescope = TSCOPE_NONE;                                     // Telescoping bounds strategy
    int m_Precision = 6;                                                         // Digits of precision in I/O
    std::string m_ExecCmd;                                                       // Command (or internal model call) that runs the model
    std::string m_SaveCmd;                                                       // Command run when a new best solution is found; empty if none
    std::string m_PreserveCmd;                                                   // User script that preserves model output; empty for the built-in option
    std::string m_DirPrefix = ".";                                               // Model subdirectory, without the processor rank
    bool m_InternalModel = false;                                                // true if the model is an internal function call, e.g. Isotherm()
    bool m_bCheckGlobalSens = false;
    bool m_bUseSurrogates = false;
    bool m_bSave = false;
    bool m_bWarmStart = false;
    bool m_bCaching = false;
    bool m_bPreserveModelOutput = false;
    bool m_bDiskless = false;
    bool m_bMultiObjProblem = false;

    // Run state
    int m_Counter = 0;                                                           // Number of model evaluations
    int m_NumCacheHits = 0;
    bool m_firstCall = true;                                                     // true until the OstModel file heading is written
    double m_CurObjFuncVal = 0.00;
    std::vector<double> m_CurMultiObjF;                                          // Latest objectives of a multi-objective evaluation

    void AddFilePair(FilePair* pFilePair);
    void AddDatabase(DatabaseABC* pDbase);
    double DisklessExecute();
    UnchangeableString GetObjFuncCategory(double* pF, int nObj);

protected: // Can be called by DecisionModule
    double StdExecute(double viol);
    friend class DecisionModule;

protected: // Can be called by SuperMUSE class
    double GatherTask(char* pDir);
    friend class SuperMUSE;
}; /* end class Model */

/**************************************************************************************************************************************************************
class SurrogateModel

Implemented in SurrogateModel.cpp, which has not yet been converted; its declaration is unchanged apart from layout.
**************************************************************************************************************************************************************/
class SurrogateModel : public ModelABC {
public:
    // Define constructors and destructors
    SurrogateModel(UnmoveableString pFileName, ModelABC* pComplex, char* pType);
    ~SurrogateModel() { DBG_PRINT("SurrogateModel::DTOR"); Destroy(); }
    void Destroy();

    // Retrieve member variables
    ObservationGroup* GetObsGroupPtr();
    ParameterGroup* GetParamGroupPtr() { return nullptr; }
    ObjectiveFunction* GetObjFuncPtr();
    double GetObjectiveFunctionValue() { return m_CurObjFuncVal; }
    void SetObjFuncVal(double curVal) { m_CurObjFuncVal = curVal; }
    int GetCounter();
    ObjFuncType GetObjFuncId() { return m_ObjFuncId; }
    UnchangeableString GetObjFuncStr();
    UnchangeableString GetModelStr() { return m_ExecCmd; }

    SurrogateParameterGroup* GetSurrogateParamGroupPtr();
    void Bookkeep(bool /*bFinal*/) {}
    int GetNumDigitsOfPrecision() { return 6; }
    bool CheckWarmStart() { return false; }

    // Model execution and output
    double Execute();
    void Execute(double* /*pF*/, int /*nObj*/) {}
    void Write(double objFuncVal);
    void WriteMetrics(std::FILE* pFile);
    void SaveBest(int /*id*/) {}
    TelescopeType GetTelescopingStrategy() { return TSCOPE_NONE; }
    void PerformParameterCorrections() {}

private:
    ObjFuncType m_ObjFuncId;
    ObservationGroup* m_pObsGroup;
    ObjectiveFunction* m_pObjFunc;
    SurrogateParameterGroup* m_pParamGroup;

    FilePair* m_FileList;
    int m_Counter;
    StringType m_ExecCmd;
    StringType m_pTypeStr;
    double m_CurObjFuncVal;

    void SetCmdToExecModel(IroncladString cmd);
    void AddFilePair(FilePair* pFilePair);
}; /* end class SurrogateModel */

#endif /* MODEL_H */
