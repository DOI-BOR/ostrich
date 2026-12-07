#ifndef PARAMETER_GROUP_WORKER
#define PARAMETER_GROUP_WORKER

#include "MyHeaderInc.h"
#include "ParameterWorker.h"
#include "ParameterABC.h"
#include <vector>
#include <string>
#include <filesystem>
#include <iostream>

//forward decs
class DatabaseABC;
class ParameterWorker;
class FilePair;
class FilePipe;
struct AugVertexList;
struct AugCircle;

/******************************************************************************
class ParameterGroup

 Represents the collection of ingeter, continuou and combinatorial parameters 
 and deals with the group of parameters as a whole unit.
******************************************************************************/
class ParameterGroupWorker {
   public:
       ParameterGroupWorker();
     ~ParameterGroupWorker(void){ DBG_PRINT("ParameterGroupWorker::DTOR"); Destroy();}
      void Destroy(void);

     void SubIntoFile(FilePipe * pPipe);
	 void SubIntoDbase(DatabaseABC * pDbase);
     void WriteDatabaseParameter(DatabaseABC * pDbase, char * find, char * replace);
     void Write(FILE * pFile, int type);     
     
     ParameterWorkerABC* GetParamPtr(int i);
     ParameterWorkerABC* GetParamPtr(IroncladString name);
     int GetNumParams(void);

     void ReadParams(double * p);
     void WriteParams(Ironclad1DArray p);
     void CheckTemplateFiles(std::vector<std::vector<std::string>> m_filePairs, std::string workerDirectory);
     void CheckMnemonics(void);
     void CheckBounds(void);
     void ExcludeParam(UnchangeableString prm);
     void WriteSuperMuseArgs(FILE * pFile);

     bool ExtractValue(char * name, bool bFixFmt, double * pVal);
     MetaParameter GetMetaParam(IroncladString name);
     bool CheckExtraction(void){ return m_bExtracted;}

     
     void SetGroupValues(ParameterWorkerABC** m_pList, ParameterWorkerABC** m_pExcl, char** m_ParamNameList,
                         int numberOfParameters, int numberOfExcluded);    

     int GetNumRealParams(void) { return m_NumRealParams; };
     int GetNumIntParams(void) { return m_NumIntParams; };


   private:      
       ParameterWorkerABC** m_pList;
       ParameterWorkerABC** m_pExcl;
      

      int m_NumParams;
      int m_NumRealParams;
      int m_NumIntParams;
      char ** m_ParamNameList; //list of parameter names
      std::vector<bool> m_ParamInTemplate;

      int m_NumExcl;
      void GetParameterNames(IroncladString pFileName);
      int  GetNextEmptyParamIdx(void);
      void InitRealParams(IroncladString pFileName);
      void InitIntParams(IroncladString pFileName);
      
      bool m_bExtracted;
}; 

#endif 

